classdef TestGaussian9Reporting < PsyRATTestBase
    %Synthetic saved-draw tests. No compiler, sampler, chain CSV, or credentials.
    properties (TestParameter)
        source = {'cmdstan','hmc','legacy'}
    end

    methods (Test)
        function testKernelMomentsAndActiveCounts(testCase)
            bp = localDraws(eye(4));
            v = [1;2;0;0];
            bt = localDraws(v*v');
            weights = [1 -1 -1 1];
            balanced = [12 12 12 12];
            unequal = [3 18 6 24];
            d = localKernel(bp,bt,balanced,weights,'dep');
            g = localKernel(bp,bt,balanced,weights,'gen');
            testCase.verifyEqual([d.pt d.ll d.ul g.pt d.icc_pt g.icc_pt],...
                [48/53 48/53 48/53 12/13 4/9 1/2],'AbsTol',1e-12);
            testCase.verifyTrue(all(isnan([d.er_scaled_var_pt d.er_contrast_var_pt ...
                d.er_scaled_var_ll d.er_contrast_var_ul])));
            d = localKernel(bp,bt,unequal,weights,'dep');
            g = localKernel(bp,bt,unequal,weights,'gen');
            testCase.verifyTrue(all(isnan([d.pt d.ll d.ul d.rel_draws'])));
            testCase.verifyEqual([g.pt d.icc_pt g.icc_pt d.bt_scaled_var_pt],...
                [288/331 4/9 1/2 -2/9],'AbsTol',1e-12);
            testCase.verifyTrue(psyrat_admissibility_hasneg(d.admissibility));
            diagnostic = psyrat_dod_admissibility_note(d,true);
            testCase.verifySubstring(diagnostic,'between-trial contrast variance: negative in 6 of 6 draws');
            testCase.verifySubstring(diagnostic,'absent from generalizability and both single-observation ICCs');
            testCase.verifyFalse(contains(diagnostic,'NOT INTERPRETABLE AS A RELIABILITY'));

            balancedActive = [12 12 3 24];
            activeWeights = [1 -1 0 0];
            map = [3 2 4 1];
            a = localKernel(bp,bt,balancedActive,activeWeights,'dep');
            b = localKernel(bp(:,map,map),bt(:,map,map),balancedActive(map),activeWeights(map),'dep');
            testCase.verifyEqual([a.pt a.icc_pt b.pt b.icc_pt],[8/9 2/5 8/9 2/5],...
                'AbsTol',1e-12);

            clean = localKernel(bp,localDraws(eye(4)),[12 12 12 13],weights,'dep');
            testCase.verifyFalse(psyrat_admissibility_hasneg(clean.admissibility));
            testCase.verifyTrue(clean.withheld_dependability);
            testCase.verifyTrue(isnan(clean.pt));
        end

        function testSavedDoDReportByOrigin(testCase,source)
            pd = localFixture([3 18 6 24],source);
            path = [tempname '.psyrat'];
            testCase.addTeardown(@() delete(path));
            psyrat_data = pd; %#ok<NASGU>
            save(path,'psyrat_data','-mat');
            loaded = load(path,'-mat');
            pd = loaded.psyrat_data;
            results = psyrat_report(pd);
            t = results.tables.dod_varcomp;
            testCase.verifyEqual(results.tables.dod_observed.Group,{'none'});
            testCase.verifyEqual(results.tables.dod_observed.Dependability,{'Withheld (unequal trials)'});
            testCase.verifyTrue(all(isnan(t{4:6,{'Point','Low_CrI','High_CrI'}}),'all'));
            testCase.verifyEqual(t.Point([1:3 7:9]),...
                [4;1;-2/9;288/331;4/9;1/2],'AbsTol',1e-12);
            testCase.verifySubstring(results.admissibility_note,'between-trial contrast variance');
            testCase.verifySubstring(strjoin(results.provenance),'underestimated reliability');

            direct = psyrat_dod_varcompt('psyrat_data',pd,'groupidx',1,...
                'map',[1 2 3 4],'obs',[12 12 12 12],'gui',0,'savefile',0);
            testCase.verifyEqual(direct.Point(6),48/53,'AbsTol',1e-12);
            remapped = psyrat_dod_varcompt('psyrat_data',pd,'groupidx',1,...
                'map',[2 1 4 3],'gui',0,'savefile',0);
            testCase.verifyEqual(remapped.Point(7:9),t.Point(7:9),'AbsTol',1e-12);
        end

        function testGroupedReportWithMixedBalanceAndGammaControl(testCase)
            equal = localFixture([12 12 12 12],'cmdstan');
            unequal = localFixture([3 18 6 24],'cmdstan');
            pd = equal;
            pd.rel.groups = {'balanced';'unequal'};
            rows = equal.rel.data;
            rows.group = repmat({'balanced'},height(rows),1);
            nextRows = unequal.rel.data;
            nextRows.group = repmat({'unequal'},height(nextRows),1);
            pd.rel.data = [rows;nextRows];
            fields = {'id_varcov','trl_varcov','b_sigma','b_cell','err_var'};
            for k = 1:numel(fields)
                name = fields{k};
                pd.rel.out.(name) = [equal.rel.out.(name) unequal.rel.out.(name)];
            end
            out = psyrat_report(pd);
            t = out.tables.dod_varcomp;
            testCase.verifyEqual(t.Point(6),48/53,'AbsTol',1e-12);
            testCase.verifyTrue(isnan(t.Point(15)));
            testCase.verifyEqual(t.Point([7 16]),[12/13;288/331],'AbsTol',1e-12);
            testCase.verifySubstring(out.admissibility_note,...
                'between-trial contrast variance: negative in 6 of 12 draws');
            testCase.verifySubstring(out.admissibility_note,'Groups with a negative variance term: unequal.');

            pd = unequal;
            pd.rel.family = 'gamma';
            gamma = psyrat_dod_varcompt('psyrat_data',pd,'groupidx',1,...
                'map',[1 2 3 4],'gui',0,'savefile',0);
            testCase.verifyEqual(gamma.Point(4:9),[4;43/72;32/35;288/331;4/9;1/2],...
                'AbsTol',1e-12);
            pd.rel = rmfield(pd.rel,'family');
            pd.rel.out.gamma_disp = struct('model','fixture');
            testCase.verifyFalse(psyrat_gaussian9_origin(pd.rel));
            virtual = localVirtual(pd,'diff');
            testCase.verifyFalse(psyrat_gaussian9_origin(virtual.rel));
            pd.rel.family = 'gaussian';
            testCase.verifyTrue(psyrat_gaussian9_origin(pd.rel));
            pd.rel.family = 'unrecorded';
            testCase.verifyTrue(psyrat_gaussian9_origin(pd.rel));
        end

        function testVirtualPairAndNoCutoffFallback(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'hmc'),'diff');
            d = localSummarize(pair,'sing_diff',1,.2);
            ds = d.relsummary.group.diffscore;
            testCase.verifyTrue(all(isnan([ds.pt ds.ll ds.ul])));
            testCase.verifyEqual([ds.icc_pt ds.trlcutoff.pt],[2/5 2/5],'AbsTol',1e-12);
            testCase.verifyEqual(ds.trlcutoff.ntrials,1);
            g = localSummarize(pair,'sing_diff',2,.2);
            gs = g.relsummary.group.diffscore;
            testCase.verifyEqual([gs.pt gs.icc_pt],[36/43 1/2],'AbsTol',1e-12);
            %A legacy cached G must keep its own label at unequal counts.
            g.relsummary = rmfield(g.relsummary,'gcoeff_name');
            gReport = psyrat_report(g,'ntrials',5);
            testCase.verifySubstring(gReport.tables.overall.Generalizability{end},'0.84');
            testCase.verifyNotEmpty(gReport.tables.cutoff.Generalizability{end});

            fallbackInput = pair;
            P = repmat(reshape([1 .9999; .9999 1],[1 2 2]),[6 1 1]);
            fallbackInput.rel.out.id_varcov = {num2cell(P)};
            fallback = localSummarize(fallbackInput,'sing_diff',1,.2);
            fs = fallback.relsummary.group.diffscore;
            testCase.verifyEqual(fs.trlcutoff.ntrials,-1);
            testCase.verifyTrue(all(isnan([fs.trlcutoff.pt fs.trlcutoff.ll fs.trlcutoff.ul])));
            tbl = psyrat_depcutofft('psyrat_data',fallback,'gui',0);
            testCase.verifyEqual(tbl{end,3},{'Withheld (unequal trials)'});

            %A cached legacy summary may contain the old finite D. The table
            %reads the actual lengths, even if the summary predates the guard.
            old = rmfield(fs,'effective_counts');
            old.pt = .91;
            old.trlcutoff.pt = .91;
            fallback.relsummary.group.diffscore = old;
            report = psyrat_report(fallback,'ntrials',5);
            testCase.verifySubstring(report.tables.overall.Dependability{end},'Withheld (unequal trials)');
            testCase.verifyEqual(report.tables.cutoff{end,3},{'Withheld (unequal trials)'});

            conflict = fallback;
            conflict.relsummary.group.diffscore.effective_counts = [12 12];
            tbl = psyrat_depcutofft('psyrat_data',conflict,'gui',0);
            testCase.verifyEqual(tbl{end,3},{'Withheld (trial count mismatch)'});
            conflict.relsummary.group.diffscore.trlcutoff.ntrials = NaN;
            tbl = psyrat_depcutofft('psyrat_data',conflict,'gui',0);
            testCase.verifyEqual(tbl{end,3},{'Withheld (trial counts unavailable)'});

            pair = localVirtual(localFixture([12 12 12 12],'cmdstan'),'diff');
            balanced = localSummarize(pair,'sing_diff',1,.2);
            testCase.verifyEqual(balanced.relsummary.group.diffscore.pt,8/9,'AbsTol',1e-12);

            ordinary = localSummarize(G108DiffFixture.rc31Build(),'sing_diff',1,.2);
            ordinaryvar = psyrat_variancet('psyrat_data',ordinary,'gui',0);
            testCase.verifyFalse(psyrat_gaussian9_origin(ordinary.rel));
            testCase.verifyTrue(isfinite(ordinary.relsummary.group.diffscore.pt));
            testCase.verifyFalse(any(contains(ordinaryvar.SEM_Dep,'Withheld')));
        end

        function testContradictoryCachedPairDoesNotRelabelEventD(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'legacy'),'diff');
            pd = localSummarize(pair,'sing_diff',1,.2);
            pd.relsummary.group.diffscore.est_type = 'generalizability';
            pd.relsummary.group.diffscore.pt = .91;
            pd.relsummary.group.diffscore.ll = .90;
            pd.relsummary.group.diffscore.ul = .92;
            report = psyrat_report(pd,'ntrials',5);
            tbl = report.tables.overall;
            testCase.verifyFalse(ismember('Generalizability',tbl.Properties.VariableNames));
            testCase.verifyEqual(tbl.Dependability{end},'Withheld (coefficient mismatch)');
            testCase.verifyTrue(all(contains(tbl.Dependability(1:2),'CI')));
            testCase.verifyEqual(report.tables.cutoff.Dependability{end},'Withheld (coefficient mismatch)');
            testCase.verifyTrue(ismember('Dependability_PointEstimate',report.tables.curve.Properties.VariableNames));

            %The named difference selector cannot override its numeric twin.
            pd.relsummary.group.diffscore.est_type = 'dependability';
            pd.relsummary.diffgcoeff_name = 'gen';
            tbl = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(tbl.Dependability{end},'Withheld (coefficient mismatch)');
            variance = psyrat_variancet('psyrat_data',pd,'gui',0);
            testCase.verifyTrue(ismember('ICC_Dep',variance.Properties.VariableNames));
            testCase.verifyFalse(ismember('ICC_Gen',variance.Properties.VariableNames));
        end

        function testUnknownCachedMetricIsWithheld(testCase)
            pd = localSummarize(localVirtual(localFixture([12 12 12 12],'legacy'),'diff'),...
                'sing_diff',2,.2);
            pd.relsummary.group.diffscore.est_type = 'unknown';
            pd.relsummary.group.diffscore.pt = .91;
            tbl = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(tbl.Generalizability{end},'Withheld (coefficient unavailable)');
            testCase.verifyTrue(all(contains(tbl.Generalizability(1:2),'CI')));

            %A bare score label cannot certify which coefficient was computed.
            summary = rmfield(pd.relsummary,{'gcoeff','gcoeff_name','diffgcoeff','diffgcoeff_name'});
            summary.group.diffscore.est_type = 'generalizability';
            pd.relsummary = summary;
            tbl = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(tbl.Reliability{end},'Withheld (coefficient unavailable)');
            testCase.verifyFalse(any(contains(tbl.Reliability,'0.91')));
        end

        function testOnlyPositiveIntegerCommonCutoffsAreReported(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'legacy'),'diff');
            for metric = 1:2
                pd = localSummarize(pair,'sing_diff',metric,.2);
                row = rmfield(pd.relsummary.group.diffscore.trlcutoff,'effective_counts');
                pd.relsummary.group.diffscore.trlcutoff = row;
                tbl = psyrat_depcutofft('psyrat_data',pd,'gui',0);
                cellValue = tbl{end,3};
                testCase.verifySubstring(cellValue{1},'CI');

                pd.relsummary.group.diffscore.trlcutoff.ntrials = 1.5;
                tbl = psyrat_depcutofft('psyrat_data',pd,'gui',0);
                testCase.verifyEqual(tbl{end,3},{'Withheld (trial counts unavailable)'});
                testCase.verifyEqual(tbl{end,2},{'---'});
            end
        end

        function testLegacyCountEvidenceAndFallbackAliases(testCase)
            pd = localSummarize(localVirtual(localFixture([3 18 6 24],'legacy'),'diff'),...
                'sing_diff',1,.2);
            score = pd.relsummary.group.diffscore;
            score.effective_counts = [3 3];
            score.pt = .91;
            score.ll = .90;
            score.ul = .92;
            pd.relsummary.group.diffscore = score;
            count = rmfield(pd.relsummary.group.event(1).dep,'meas');
            pd.relsummary.group.event(1).dep = count;
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial count mismatch)');

            pd.relsummary.group.diffscore = rmfield(score,'effective_counts');
            pd.relsummary.group.event(1).dep.meas = 3;
            pd.relsummary.group.event(2).dep.meas = 3;
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial count mismatch)');

            %A shared median is credible when each recorded mean differs.
            pd.relsummary.group.event(2).trlinfo.med = 3;
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifySubstring(t.Dependability{end},'0.91');

            %A fallback and its observed reference describe one evaluation.
            pd.relsummary.group.diffscore.trlcutoff.ntrials = -1;
            pd.relsummary.group.diffscore.trlcutoff.effective_counts = [3 18];
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial count mismatch)');
            t = psyrat_depcutofft('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial count mismatch)');
        end

        function testLegacyPairRebuildsDiagnosticsAndKeepsGLabel(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'legacy'),'diff');
            pair.rel.out.trl_varcov = {num2cell(4*cell2mat(pair.rel.out.trl_varcov{1}))};
            pair.rel.out.sd_trl = {num2cell(2*cell2mat(pair.rel.out.sd_trl{1}))};
            pd = localSummarize(pair,'sing_diff',2,.2);
            score = pd.relsummary.group.diffscore;
            row = score;
            row.ntrials = -1;
            row = rmfield(row,{'admissibility','trlcutoff'});
            pd.relsummary.group.diffscore.trlcutoff = row;
            pd.relsummary = rmfield(pd.relsummary,{'admissibility_note','gcoeff_name'});
            report = psyrat_report(pd,'ntrials',5);
            testCase.verifySubstring(report.admissibility_note,'absolute error variance: negative in 6 of 6 draws');
            testCase.verifySubstring(report.cutoff_note,'adequate generalizability');
            testCase.verifySubstring(report.tables.cutoff.Generalizability{end},'0.84');
        end

        function testIncompleteAlternativesStillConstrainCachedCounts(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'legacy'),'diff');
            pd = localSummarize(pair,'sing_diff',1,.2);
            pd.relsummary.group.diffscore.effective_counts = [18 18];
            pd.relsummary.group.diffscore.pt = .91;
            pd.relsummary.group.diffscore.ll = .90;
            pd.relsummary.group.diffscore.ul = .92;
            ev = pd.relsummary.group.event;
            ev(1).dep = rmfield(ev(1).dep,'meas');
            ev(2).trlinfo.med = NaN;
            pd.relsummary.group.event = ev;
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial count mismatch)');
            cutoff = psyrat_depcutofft('psyrat_data',pd,'gui',0);
            testCase.verifySubstring(cutoff.Dependability{end},'CI');

            control = localVirtual(localFixture([12 12 12 12],'legacy'),'diff');
            pd = localSummarize(control,'sing_diff',1,.2);
            ev = pd.relsummary.group.event;
            ev(1).dep = rmfield(ev(1).dep,'meas');
            ev(2).trlinfo.med = NaN;
            pd.relsummary.group.event = ev;
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifySubstring(t.Dependability{end},'0.89 CI');
            pd.relsummary.group.diffscore = rmfield(pd.relsummary.group.diffscore,'effective_counts');
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Dependability{end},'Withheld (trial counts unavailable)');

            %A sole observed count can also contradict both alternatives.
            %Unequal trials support G, but conflicting count evidence cannot
            %authenticate the cached score's trial lengths.
            pd = localSummarize(pair,'sing_diff',2,.2);
            ev = pd.relsummary.group.event;
            ev(1).dep.meas = 18;
            ev(2).dep = rmfield(ev(2).dep,'meas');
            pd.relsummary.group.event = ev;
            pd.relsummary.group.diffscore = rmfield(pd.relsummary.group.diffscore,'effective_counts');
            t = psyrat_depoverallt('psyrat_data',pd,'gui',0);
            testCase.verifyEqual(t.Generalizability{end},'Withheld (trial count mismatch)');
        end

        function testConflictingFallbackMetricWithholdsBothAliases(testCase)
            pd = localSummarize(localVirtual(localFixture([3 18 6 24],'legacy'),'diff'),...
                'sing_diff',2,.2);
            attained = pd.relsummary.group.diffscore.trlcutoff;
            cached = attained;
            cached.ntrials = -1;
            cached.effective_counts = [3 18];
            cached.est_type = 'dependability';
            if isfield(cached,'admissibility')
                cached = rmfield(cached,'admissibility');
            end
            pd.relsummary.group.diffscore.trlcutoff = cached;

            report = psyrat_report(pd,'ntrials',5);
            testCase.verifyEqual(report.tables.overall.Generalizability{end},'Withheld (coefficient mismatch)');
            testCase.verifyEqual(report.tables.cutoff.Generalizability{end},'Withheld (coefficient mismatch)');
            pd.relsummary.group.diffscore.trlcutoff.est_type = 'unknown';
            report = psyrat_report(pd,'ntrials',5);
            testCase.verifyEqual(report.tables.overall.Generalizability{end},'Withheld (coefficient unavailable)');
            testCase.verifyEqual(report.tables.cutoff.Generalizability{end},'Withheld (coefficient unavailable)');

            %A corrupt attained row is independent of the observed reference.
            attained.est_type = 'dependability';
            attained.cutoff_extrapolated = true;
            pd.relsummary.group.diffscore.trlcutoff = attained;
            report = psyrat_report(pd,'ntrials',5);
            testCase.verifySubstring(report.tables.overall.Generalizability{end},'0.84');
            testCase.verifySubstring(report.tables.cutoff.Generalizability{end},'Withheld (coefficient mismatch)');
            testCase.verifySubstring(report.cutoff_note,'The corresponding coefficient is withheld.');
            testCase.verifyFalse(contains(report.cutoff_note,'projected coefficient is retained'));

            %An extrapolation flag on an event also survives a withheld value.
            attained.est_type = 'generalizability';
            attained.cutoff_extrapolated = false;
            pd.relsummary.group.diffscore.trlcutoff = attained;
            pd.relsummary.gcoeff_name = 'dep';
            pd.relsummary.group.event(1).trlcutoff = 20;
            pd.relsummary.group.event(1).cutoff_extrapolated = true;
            report = psyrat_report(pd,'ntrials',5);
            testCase.verifySubstring(report.tables.cutoff.Reliability{1},'Withheld (coefficient mismatch)');
            testCase.verifySubstring(report.cutoff_note,'The corresponding coefficient is withheld.');
            testCase.verifyFalse(contains(report.cutoff_note,'projected coefficient is retained'));
            varcomp = psyrat_variancet('psyrat_data',pd,'gui',0);
            testCase.verifyTrue(all(contains(varcomp.ICC,'Withheld (coefficient mismatch)')));
        end

        function testDetailedVarianceTableChecksCachedIccType(testCase)
            pair = localVirtual(localFixture([3 18 6 24],'legacy'),'diff');
            damaged = localSummarize(pair,'sing_diff',1,.2);
            damaged.relsummary.group.diffscore.est_type = 'generalizability';
            details = localDiffVarianceFigure(testCase,damaged);
            tableHandle = findall(details,'Type','uitable');
            testCase.assertNumElements(tableHandle,1);
            testCase.verifyTrue(all(contains(tableHandle.Data(1:2,8),'CI')));
            testCase.verifyEqual(tableHandle.Data{end,8},'Withheld (coefficient mismatch)');

            folder = tempname;
            mkdir(folder);
            testCase.addTeardown(@() rmdir(folder,'s'));
            localSaveShadow(testCase,folder);
            global PSYRAT_GAUSSIAN9_TEST_TARGET
            PSYRAT_GAUSSIAN9_TEST_TARGET = fullfile(folder,'pair-components.csv');
            localFire(testCase,details,'Save Table');
            exported = fileread(PSYRAT_GAUSSIAN9_TEST_TARGET);
            testCase.verifySubstring(exported,'Withheld (coefficient mismatch)');

            close(details);
            clean = localSummarize(pair,'sing_diff',2,.2);
            clean.relsummary = rmfield(clean.relsummary,'gcoeff_name');
            details = localDiffVarianceFigure(testCase,clean);
            tableHandle = findall(details,'Type','uitable');
            testCase.assertNumElements(tableHandle,1);
            testCase.verifyEqual(strtrim(tableHandle.Data{end,8}),'0.50 CI [0.50 0.50]');
        end

        function testPartialVirtualOriginsPreserveTheRestriction(testCase)
            markers = {'dod_virtual_source','dod_virtual_events','dod_virtual_group','dod_map'};
            source = localFixture([3 18 6 24],'legacy');
            original = localVirtual(source,'diff');
            for k = 1:numel(markers)
                partial = original;
                partial.rel = rmfield(partial.rel,markers(~strcmp(markers{k},markers)));
                testCase.verifyTrue(psyrat_gaussian9_origin(partial.rel),markers{k});
                out = localSummarize(partial,'sing_diff',1,.2);
                testCase.verifyTrue(isnan(out.relsummary.group.diffscore.pt),markers{k});
                t = psyrat_variancet('psyrat_data',out,'gui',0);
                testCase.verifyTrue(all(contains(t.SEM_Dep,'Withheld')),markers{k});
                partial.rel.family = 'gamma';
                testCase.verifyFalse(psyrat_gaussian9_origin(partial.rel),markers{k});
            end
            partial = localVirtual(source,'single');
            partial.rel = rmfield(partial.rel,{'dod_virtual_source','dod_virtual_group','dod_map'});
            testCase.verifyTrue(psyrat_gaussian9_origin(partial.rel));
            out = localSummarize(partial,'sing',1,.2);
            testCase.verifyTrue(isnan(out.relsummary.group.event.witsd.m));
        end

        function testVirtualEventAndBoundsRemainAvailable(testCase)
            pd = localFixture([12 12 12 12],'legacy');
            event = localVirtual(pd,'single');
            summary = localSummarize(event,'sing',1,.2);
            e = summary.relsummary.group.event;
            testCase.verifyEqual([e.dep.m e.icc.m e.betsd.m],[6/7 1/3 1],'AbsTol',1e-12);
            testCase.verifyTrue(all(isnan([e.witsd.m e.witsd.ll e.witsd.ul])));
            testCase.verifyEqual(event.rel.out.mu_source,'estimated');
            [~,criterion,~] = psyrat_cutscore_sing('gcoeff',1,'bp',event.rel.out.sig_u,...
                'wp',sqrt(event.rel.out.sig_e.^2 + event.rel.out.sig_trl.^2),...
                'mu',event.rel.out.mu,'cut',0,'obs',12,'CI',.95);
            testCase.verifyEqual(criterion,30/31,'AbsTol',1e-12);
            summary.relsummary.group.event.witsd = struct('m',1,'ll',1,'ul',1);
            t = psyrat_variancet('psyrat_data',summary,'gui',0);
            testCase.verifyEqual(t.Within_StdDev,{'Withheld (undefined mean)'});
            testCase.verifyEqual(t.SEM_Dep,{'Withheld (undefined mean)'});
            fig = psyrat_ptintervalplot('psyrat_data',summary,'stat','wit');
            testCase.verifyEmpty(findall(fig,'Type','errorbar'));
            testCase.verifyNotEmpty(findall(fig,'-property','String',...
                'String','Gaussian DoD residual SD and SEM are withheld because their posterior means do not exist.'));
            pd.rel.out = rmfield(pd.rel.out,'b_cell');
            legacy = localVirtual(pd,'single');
            testCase.verifyEqual(legacy.rel.out.mu_source,'unavailable');
        end

        function testViewerAndDirectObservedAndComponentExports(testCase)
            pd = localFixture([3 18 6 24],'legacy');
            warningState = warning('off','psyrat:negerrvar');
            testCase.addTeardown(@() warning(warningState));
            saved = [tempname '.psyrat'];
            testCase.addTeardown(@() delete(saved));
            psyrat_data = pd; %#ok<NASGU>
            save(saved,'psyrat_data','-mat');
            psyrat_startview('file',saved);
            setup = localFigure(testCase,'DoD Reliability Setup');
            localFire(testCase,setup,'Generate DoD');
            shown = localFigure(testCase,'DoD Reliability Outputs');
            testCase.verifyEmpty(findall(shown,'Type','image'));
            testCase.verifyFalse(isfield(shown.UserData,'dodgrid'));
            menus = findall(setup,'Style','popupmenu','Visible','on');
            testCase.verifyFalse(any(arrayfun(@(m) ...
                isequal(cellstr(m.String),{'Dependability';'Generalizability'}),menus)));
            testCase.verifyTrue(all(isnan(shown.UserData.dodtable.dep.rel_draws)));
            testCase.verifySubstring(shown.UserData.dodtable.adm_note,...
                'absent from generalizability and both single-observation ICCs');
            t = findall(shown,'Type','uitable');
            testCase.verifyEqual(t.Data{1,2},'Withheld');
            testCase.verifyEqual(t.Data{2,2},round(288/331,4));
            testCase.verifyNotEmpty(findall(shown,'Tag','psyrat_gaussian9_disclosure'));
            ed = findall(setup,'Style','edit','Visible','on');
            testCase.assertNumElements(ed,4);
            set(ed,'String','12');
            localFire(testCase,setup,'Generate DoD');
            shown = localFigure(testCase,'DoD Reliability Outputs');
            testCase.verifyEqual(shown.UserData.dodtable.dep.pt,48/53,'AbsTol',1e-12);
            testCase.verifyEmpty(findall(shown,'Type','image'));

            folder = tempname;
            mkdir(folder);
            testCase.addTeardown(@() rmdir(folder,'s'));
            figfile = fullfile(folder,'conditional.fig');
            savefig(shown,figfile);
            reopened = openfig(figfile,'new','invisible');
            testCase.verifyEmpty(findall(reopened,'Type','image'));
            testCase.verifyEqual(reopened.UserData.dodtable.dep.pt,48/53,'AbsTol',1e-12);
            testCase.verifyNotEmpty(findall(reopened,'Tag','psyrat_gaussian9_disclosure'));
            localSaveShadow(testCase,folder);
            psyrat_dod_observedt('psyrat_data',pd,'groupidx',1,'map',[1 2 3 4],'gui',1);
            observed = localFigure(testCase,'Observed Difference-of-Differences Reliability');
            localSavedExports(testCase,observed,folder,'observed');

            psyrat_dod_varcompt('psyrat_data',pd,'groupidx',1,'map',[1 2 3 4],'gui',1);
            varcomp = localFigure(testCase,'DoD Variance Components');
            localSavedExports(testCase,varcomp,folder,'variance');

            out = psyrat_report(pd,'outdir',folder,'format','.xlsx');
            for k = 1:numel(out.files)
                cells = readcell(out.files{k},'UseExcel',false);
                testCase.verifyTrue(any(localTextMatches(cells,'effective trial counts differ'),'all'));
                testCase.verifyTrue(any(localTextMatches(cells,'between-trial contrast variance'),'all'));
            end
        end

        function testConsoleSuppressesOnlyGaussian9ResidualSummaryRows(testCase)
            source = sprintf(['name Mean MCSE SD\n b_sigma_cell[1] 0 1 2\n' ...
                ' err_var_Cell[1] 23 4 8\n err_var_Cell.2 11 2 7\n sd_id[1] 2 1 1\n']);
            shown = psyrat_gaussian9_console_summary(source);
            testCase.verifyFalse(contains(shown,'err_var_Cell'));
            testCase.verifySubstring(shown,'b_sigma_cell[1] 0 1 2');
            testCase.verifySubstring(shown,'sd_id[1] 2 1 1');
            testCase.verifySubstring(shown,'MCSE are withheld');
            other = 'err_var_Cell_extra[1] 2 1';
            testCase.verifyEqual(psyrat_gaussian9_console_summary(other),other);
        end
    end
end

function val = localKernel(bp,bt,obs,weights,est)
val = psyrat_dodiffrel('bp',bp,'bt',bt,'er_var',zeros(size(bp,1),4),...
    'obs',obs,'cvec',weights,'est',est,'CI',.95,'gaussian9',true);
end

function draws = localDraws(matrix)
draws = repmat(reshape(matrix,[1 4 4]),[6 1 1]);
end

function pd = localFixture(counts,source)
pd = PsyRATTestDataFactory.makeDoDRelData();
pd.rel.groups = 'none';
if ~strcmp(source,'legacy')
    pd.rel.family = 'gaussian';
    pd.rel.engine = source;
end
rows = cell(0,4);
for id = 1:3
    for e = 1:4
        for n = 1:counts(e)
            rows(end+1,:) = {sprintf('p%d',id),'none',pd.rel.events{e},n}; %#ok<AGROW>
        end
    end
end
pd.rel.data = cell2table(rows,'VariableNames',{'id','group','event','meas'});
v = [1;2;0;0];
pd.rel.out.id_varcov = {localDraws(eye(4))};
pd.rel.out.trl_varcov = {localDraws(v*v')};
pd.rel.out.b_sigma = {zeros(6,4)};
pd.rel.out.err_var = {ones(6,4)};
pd.rel.out.b_cell = {2*ones(6,4)};
pd.rel.out.conv.data = {{'param','n_eff','Rhat';'b_cell[1]',200,1.0}};
end

function pd = localVirtual(pd,mode)
if strcmp(mode,'single')
    args = {'eventidx',1};
else
    args = {'eventpair',[1 2]};
end
pd = psyrat_dod_build_virtual_rel('psyrat_data',pd,'groupidx',1,'mode',mode,args{:});
end

function pd = localSummarize(pd,analysis,metric,threshold)
pd = psyrat_relsummary('psyrat_data',pd,'analysis',analysis,...
    'depcutoff',threshold,'meascutoff',2,'depcentmeas',1,...
    'gcoeff',metric,'diffgcoeff',metric,'interactive',false,'CI',.95);
end

function out = localDiffVarianceFigure(testCase,pd)
name = ['Point and 95% Interval Estimates for the Between- ' ...
    'and Within-Person Standard Deviations, SEMs, and ICCs'];
previous = findall(groot,'Type','figure','Name',name);
if ~isempty(previous)
    close(previous);
end
psyrat_variancet('psyrat_data',pd,'gui',1);
fig = localFigure(testCase,name);
localFire(testCase,fig,'View All Standard Deviations');
out = localFigure(testCase,'All Standard Deviation Components');
end

function fig = localFigure(testCase,name)
fig = findall(groot,'Type','figure','Name',name);
testCase.assertNumElements(fig,1);
end

function localFire(testCase,fig,label)
buttons = findall(fig,'Style','pushbutton');
selected = arrayfun(@(h) contains(strjoin(string(h.String)),label),buttons);
button = buttons(selected);
testCase.assertNumElements(button,1);
cb = button.Callback;
feval(cb{1},button,[],cb{2:end});
end

function localSaveShadow(testCase,folder)
fid = fopen(fullfile(folder,'uiputfile.m'),'w');
testCase.assertGreaterThan(fid,0);
fprintf(fid,'%s\n',...
    'function [name,folder] = uiputfile(varargin)',...
    'global PSYRAT_GAUSSIAN9_TEST_TARGET',...
    '[folder,name,ext] = fileparts(PSYRAT_GAUSSIAN9_TEST_TARGET);',...
    'name = [name ext];',...
    'end');
fclose(fid);
addpath(folder,'-begin');
rehash;
testCase.addTeardown(@() localRemoveSaveShadow(folder));
testCase.assertEqual(which('uiputfile'),fullfile(folder,'uiputfile.m'));
end

function localRemoveSaveShadow(folder)
rmpath(folder);
clear uiputfile;
clear global PSYRAT_GAUSSIAN9_TEST_TARGET;
end

function localSavedExports(testCase,fig,folder,stem)
global PSYRAT_GAUSSIAN9_TEST_TARGET
for ext = {'.csv','.xlsx'}
    file = fullfile(folder,[stem ext{1}]);
    PSYRAT_GAUSSIAN9_TEST_TARGET = file;
    localFire(testCase,fig,'Save Table');
    testCase.assertTrue(isfile(file));
    if strcmp(ext{1},'.csv')
        testCase.verifySubstring(fileread(file),'effective trial counts differ');
        testCase.verifySubstring(fileread(file),'between-trial contrast variance');
        testCase.verifySubstring(fileread(file),'absent from generalizability and both single-observation ICCs');
    else
        cells = readcell(file,'UseExcel',false);
        testCase.verifyTrue(any(localTextMatches(cells,'effective trial counts differ'),'all'));
        testCase.verifyTrue(any(localTextMatches(cells,'between-trial contrast variance'),'all'));
        if strcmp(stem,'observed')
            testCase.verifyTrue(any(localTextMatches(cells,'Withheld (unequal trials)'),'all'));
        else
            row = find(localTextMatches(cells(:,1),'Error contrast variance (unscaled)'),1);
            testCase.assertNotEmpty(row);
            testCase.verifyTrue(all(cellfun(@(x) isempty(x) || all(ismissing(x)),cells(row,2:4))));
        end
    end
end
end

function matches = localTextMatches(cells,needle)
matches = cellfun(@(x) (ischar(x) || isstring(x)) && contains(x,needle),cells);
end
