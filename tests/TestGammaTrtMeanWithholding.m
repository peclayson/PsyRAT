classdef TestGammaTrtMeanWithholding < PsyRATTestBase
    methods (Test)
        function freshSummaryAndScriptedReporting(t)
            pd = localFitCarrier();
            folder = tempname;
            mkdir(folder);
            t.addTeardown(@() rmdir(folder,'s'));
            for definition = 1:3
                for kind = 1:2
                    for visits = [1 3 5]
                        summary = localSummary(pd,kind,definition,visits);
                        ev = summary.relsummary.group.event;
                        t.verifyEqual(summary.rel.out,pd.rel.out);
                        t.verifyEqual(summary.relsummary.nobservedocc,3);
                        t.verifyEqual(summary.relsummary.nocc,visits);
                        t.verifyEqual(ev.rel.meas,4);
                        t.verifyEqual(ev.goodn,4);
                        t.verifySubstring(summary.relsummary.component_mean_notice,'posterior means are infinite');
                        for item = {'betsd','sig_id'; 'witsd','sig_err'}'
                            stats = ev.(item{1});
                            t.verifyTrue(isnan(stats.m));
                            t.verifyEqual(stats.point_status,'withheld');
                            t.verifyEqual(stats.interval_status,'available');
                            t.verifyEqual([stats.ll stats.ul],quantile(pd.rel.out.(item{2}),[.1 .9]), ...
                                'AbsTol',1e-12);
                        end
                        [signal,err] = localScore(pd.rel.out,kind,definition,4,visits);
                        draws = signal./(signal+err);
                        t.verifyEqual([ev.rel.ll ev.rel.m ev.rel.ul], ...
                            [quantile(draws,.1) mean(draws) quantile(draws,.9)],'AbsTol',1e-12);
                        [signal,iccError] = localScore(pd.rel.out,kind,definition,1,1);
                        t.verifyEqual(ev.icc.m,mean(signal./(signal+iccError)),'AbsTol',1e-12);
                        V = psyrat_variancet('psyrat_data',summary,'gui',0);
                        key = {'SEM_Dep','SEM_Gen'};
                        t.verifyEqual(V.(key{kind}){1},localCI(sqrt(err),.8));
                    end
                end
            end
            R = psyrat_report(summary,'ntrials',4,'outdir',folder,'format','.csv');
            t.verifyEqual(R.tables.curve.Generalizability_PointEstimate(4),round(ev.rel.m,4));
            t.verifyNumElements(R.files,3);
            t.verifyTrue(all(isfile(R.files)));
            t.verifyFalse(isfield(R.tables,'variance'));
        end

        function legacyMatReopensThroughGuiAndSavesBothTables(t)
            folder = localSaveFolder(t);
            psyrat_data = localFitCarrier(); %#ok<NASGU>
            psyrat_data.rel = rmfield(psyrat_data.rel,'family');
            file = fullfile(folder,'legacy.psyrat');
            psyrat_save_result(file,psyrat_data);
            before = filereadBytes(file);

            psyrat_startview('file',file);
            setup = findall(groot,'Type','figure','Name','View Results Setup');
            t.assertNumElements(setup,1);
            buttons = findall(setup,'Style','pushbutton');
            generate = buttons(arrayfun(@(h) any(contains(string(h.String),'Generate')),buttons));
            t.assertNumElements(generate,1);
            cb = generate.Callback;
            inputs = cb{end};
            inputs.relcutoff.String = '0.1';
            inputs.depgen.Value = 1;
            inputs.equistab.Value = 3;
            inputs.plotrel.Value = 0;
            inputs.ploticc.Value = 0;
            inputs.plotbetsd.Value = 0;
            inputs.relcutt.Value = 0;
            inputs.overallt.Value = 0;
            inputs.sdt.Value = 1;
            localPress(t,setup,'Generate',[]);
            stats = localFigure(t,'Credible Intervals for SDs and SEMs');
            tab = findobj(stats,'Type','uitable');
            V = tab.Data;
            t.verifyEqual(V{1,2},localCI(psyrat_data.rel.out.sig_id,.95));
            t.verifyEqual(V{1,3},localCI(psyrat_data.rel.out.sig_err,.95));
            t.verifySubstring(V{1,4},'Withheld CI');
            t.verifyFalse(contains(V{1,5},'Withheld'));
            localPress(t,stats,'View All',[]);
            allStats = localFigure(t,'Credible Intervals for All Standard Deviation Components');
            allTab = findobj(allStats,'Type','uitable');
            fields = {'sig_id','sig_occ','sig_trl','sig_occxid','sig_trlxid','sig_trlxocc','sig_err'};
            for k = 1:numel(fields)
                t.verifyEqual(allTab.Data{1,k+1},localCI(psyrat_data.rel.out.(fields{k}),.95));
            end
            for ext = [".csv" ".xlsx"]
                localVerifyExport(t,stats,fullfile(folder,"variance"+ext),3);
                localVerifyExport(t,allStats,fullfile(folder,"all-sds"+ext),7);
            end
            t.verifyEqual(filereadBytes(file),before);
        end

        function staleSummaryAndGaussianPlotControls(t)
            pd = localFitCarrier();
            summary = localSummary(pd,1,3,1);
            summary.relsummary.group.event.betsd.m = 76543;
            summary.relsummary.group.event.witsd.m = 87654;
            for pair = {'bet','sig_id'; 'wit','sig_err'}'
                h = psyrat_ptintervalplot('psyrat_data',summary,'stat',pair{1});
                bounds = quantile(pd.rel.out.(pair{2}),[.1 .9]);
                t.verifyEqual(h.Marker,'none');
                t.verifyEmpty(h.Parent.Legend);
                t.verifyEqual([h.YData h.YData+h.YPositiveDelta],bounds,'AbsTol',1e-12);
                words = string(h.Parent.Title.String);
                t.verifyTrue(any(contains(words,'these Gamma 5')));
                t.verifyTrue(any(contains(words,'80% credible intervals.')));
                drawnow;
                caption = h.Parent.Title;
                caption.Units = 'pixels';
                box = getpixelposition(h.Parent);
                t.verifyLessThan(caption.Extent(3),box(3));
            end
            h = psyrat_ptintervalplot('psyrat_data',summary,'stat','icc');
            t.verifyEqual(h.Marker,'.');
            t.verifyEmpty(h.Parent.Legend);
            t.verifyEqual(h.YData,summary.relsummary.group.event.icc.m,'AbsTol',1e-12);
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.Between_StdDev{1},localCI(pd.rel.out.sig_id,.8));
            t.verifyEqual(V.Within_StdDev{1},localCI(pd.rel.out.sig_err,.8));

            pd.rel.out = rmfield(pd.rel.out,'gamma_disp');
            pd.rel.family = 'gaussian';
            supported = localSummary(pd,1,3,1);
            t.verifyFalse(isfield(supported.relsummary,'component_mean_notice'));
            t.verifyEqual(supported.relsummary.group.event.betsd.m,mean(pd.rel.out.sig_id));
            comparison = psyrat_ptintervalplot('psyrat_data',supported,'stat','icc');
            t.verifyEmpty(comparison.Parent.Legend);   %no groups, no key (G244)
            V = psyrat_variancet('psyrat_data',supported,'gui',0);
            [~,errorDraws] = localScore(pd.rel.out,1,3,4,1);
            t.verifyEqual(V.SEM_Dep{1},sprintf(' %0.2f CI [%0.2f %0.2f]', ...
                mean(sqrt(errorDraws)),quantile(sqrt(errorDraws),[.1 .9])));
        end

        function separatesMissingAndInvalidIntervals(t)
            pd = localFitCarrier();
            summary = localSummary(pd,2,1,1);
            summary.relsummary.data.g.e.sig_id.raw = [];
            summary.relsummary.data.g.e.sig_err.raw(1) = NaN;
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.Between_StdDev{1},'Withheld (CI unavailable)');
            t.verifyEqual(V.Within_StdDev{1},'Withheld (invalid draws)');
            t.verifyEqual(V.SEM_Gen{1},'Withheld (invalid draws)');
            summary.relsummary.data.g.e.sig_err.raw = pd.rel.out.sig_err;
            summary.relsummary.group.event.rel.meas = NaN;
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.SEM_Gen{1},'Withheld (CI unavailable)');
            summary = localSummary(pd,2,1,1);
            summary.relsummary.ciperc = 1;
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.Between_StdDev{1},'Withheld (100% CI unavailable)');
            t.verifyEqual(V.SEM_Gen{1},'Withheld (100% CI unavailable)');
        end

        function modelSourceIdentifiesLegacyGammaWithoutDispersionStamp(t)
            pd = localFitCarrier();
            pd.rel = rmfield(pd.rel,'family');
            pd.rel.out = rmfield(pd.rel.out,'gamma_disp');
            pd.rel.stan_in = {{'real Intercept_nu;'; 'target += gamma_lpdf(meas | alpha, beta);'}};
            summary = localSummary(pd,1,3,1);
            t.verifyTrue(isnan(summary.relsummary.group.event.betsd.m));
            pd.rel.stan_in = {{'real pop_int;'; 'target += normal_lpdf(meas | mu, sigma);'}};
            summary = localSummary(pd,1,3,1);
            t.verifyEqual(summary.relsummary.group.event.betsd.m,mean(pd.rel.out.sig_id));
            pd.rel.analysis = 'trt_diff';
            t.verifyEmpty(psyrat_gamma_trt_mean_notice(pd.rel));
            pd.rel.family = 'gamma';
            t.verifySubstring(psyrat_gamma_trt_mean_notice(pd.rel),'Gamma 10');
            pd.rel.analysis = 'ic_diff';
            t.verifyEmpty(psyrat_gamma_trt_mean_notice(pd.rel));
        end

        function differenceScoreWithholdsThePerEventMeans(t)
            % Analysis 10 prints one SD and one SEM per event. Their means are infinite under
            % its half-t priors. Everything else must equal the summary of the same draws
            % under the Gaussian label, which shows the means.
            gamma = localDifferenceCarrier();
            normal = gamma; normal.rel.family = 'gaussian';
            tail = @(x) extractAfter(x,'CI');
            for definition = 1:3
                for kind = 1:2
                    [g,n] = deal(localDifferenceSummary(gamma,kind,definition),localDifferenceSummary(normal,kind,definition));
                    t.verifySubstring(g.relsummary.component_mean_notice,'Gamma 10');
                    t.verifyFalse(isfield(n.relsummary,'component_mean_notice'));
                    t.verifyEqual(g.relsummary.group.diffscore,n.relsummary.group.diffscore);
                    V = psyrat_variancet('psyrat_data',g,'gui',0);
                    W = psyrat_variancet('psyrat_data',n,'gui',0);
                    t.verifyEqual(V.Properties.VariableNames,W.Properties.VariableNames);
                    for e = 1:2
                        a = g.relsummary.group.event(e); b = n.relsummary.group.event(e);
                        for item = {'betsd','witsd'}
                            t.verifyTrue(isnan(a.(item{1}).m) && b.(item{1}).m > 0);
                            t.verifyEqual(a.(item{1}).point_status,'withheld');
                            t.verifyEqual([a.(item{1}).ll a.(item{1}).ul],[b.(item{1}).ll b.(item{1}).ul],'AbsTol',1e-12);
                        end
                        t.verifyEqual({a.icc a.rel a.goodn},{b.icc b.rel b.goodn});
                        for column = 2:4                %the two SDs and the SEM
                            [x,y] = deal(V{e,column}{1},W{e,column}{1});
                            t.verifyTrue(startsWith(x,'Withheld CI ['));
                            t.verifyEqual(tail(x),tail(y));
                        end
                        t.verifyEqual(V{e,5},W{e,5});  %the ICC keeps its point estimate
                    end
                end
            end
            h = psyrat_ptintervalplot('psyrat_data',g,'stat','bet');
            t.verifyTrue(all(strcmp({h.Marker},'none')));
            h = psyrat_ptintervalplot('psyrat_data',n,'stat','bet');
            t.verifyFalse(any(strcmp({h.Marker},'none')));
            psyrat_variancet('psyrat_data',g,'gui',1);
            fig = localFigure(t,'Credible Intervals for SDs and SEMs');
            localVerifyExport(t,fig,fullfile(localSaveFolder(t),"variance.csv"),3);
        end

        function reportFilesWithoutWithheldAveragesGiveNoReason(t)
            % psyrat_report writes the cutoff, overall and curve tables of analyses 5 and 10.
            % They hold G or D only, so no file may say that averages are withheld.
            folder = tempname;
            mkdir(folder);
            t.addTeardown(@() rmdir(folder,'s'));
            for pd = {localSummary(localFitCarrier(),2,3,1), localDifferenceSummary(localDifferenceCarrier(),2,3)}
                R = psyrat_report(pd{1},'ntrials',4,'outdir',fullfile(folder,pd{1}.rel.analysis),'format','.csv');
                t.verifyGreaterThanOrEqual(numel(R.files),3);
                for k = 1:numel(R.files)
                    t.verifyFalse(contains(fileread(R.files{k}),'Withheld'),R.files{k});
                end
            end
        end

        function explicitTrtHandlesEmptyAndAbsentLegacyAnalysis(t)
            pd = localFitCarrier();
            clean = localSummary(pd,1,3,1);
            for absent = [false true]
                legacy = pd;
                if absent
                    legacy.rel = rmfield(legacy.rel,'analysis');
                else
                    legacy.rel.analysis = '';
                end
                summary = localSummary(legacy,1,3,1);
                t.verifyEqual(summary.rel.analysis,'trt');
                t.verifyEqual(summary.rel.out,legacy.rel.out);
                ev = summary.relsummary.group.event;
                t.verifyTrue(isnan(ev.betsd.m) && isnan(ev.witsd.m));
                t.verifyEqual(ev.observed_trlinfo.mean,4);
                t.verifyEqual(ev.betsd.ll,quantile(pd.rel.out.sig_id,.1),'AbsTol',1e-12);
                t.verifyEqual(ev.rel.m,clean.relsummary.group.event.rel.m);
            end
        end

        function missingCacheAndUnusedMalformedSemComponent(t)
            pd = localFitCarrier();
            summary = localSummary(pd,2,1,1);
            clean = psyrat_variancet('psyrat_data',summary,'gui',0);
            summary.relsummary.data.g.e = rmfield(summary.relsummary.data.g.e,'sig_id');
            summary.relsummary.group.event.betsd.m = 54321;
            summary.relsummary.data.g.e.sig_trl.raw = struct('unexpected',1);
            tableResult = psyrat_variancet('psyrat_data',summary,'gui',1);
            t.verifyEqual(tableResult.Between_StdDev,clean.Between_StdDev);
            t.verifyEqual(tableResult.SEM_Gen,clean.SEM_Gen);
            h = psyrat_ptintervalplot('psyrat_data',summary,'stat','bet');
            t.verifyEqual(h.YData,quantile(pd.rel.out.sig_id,.1),'AbsTol',1e-12);
            fig = localFigure(t,'Credible Intervals for SDs and SEMs');
            localPress(t,fig,'View All',[]);
            allFig = localFigure(t,'Credible Intervals for All Standard Deviation Components');
            allTable = findobj(allFig,'Type','uitable');
            t.verifyEqual(allTable.Data{1,2},clean.Between_StdDev{1});
            t.verifyEqual(allTable.Data{1,4},'Withheld (invalid draws)');

            summary.relsummary.data.g.e = rmfield(summary.relsummary.data.g.e,'sig_err');
            summary.rel.out = rmfield(summary.rel.out,'sig_err');
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.SEM_Gen{1},'Withheld (CI unavailable)');
            summary.relsummary = rmfield(summary.relsummary,'ciperc');
            V = psyrat_variancet('psyrat_data',summary,'gui',0);
            t.verifyEqual(V.Between_StdDev{1},'Withheld (CI width unavailable)');
            t.verifyEqual(V.ICC_Gen,clean.ICC_Gen);
            h = psyrat_ptintervalplot('psyrat_data',summary,'stat','bet');
            t.verifyTrue(isnan(h.YData));
            t.verifyTrue(any(contains(string(h.Parent.Title.String),'interval width unavailable')));
        end

        function legacyCacheFallbackUsesFitLabelAndNotColumnOrder(t)
            pd = localSummary(localFitCarrier(),1,3,1);
            pd.rel.groups = {'a','b'};
            pd.rel.events = {'x','y'};
            pd.rel.out.labels = {'b_;_y','a_;_x','b_;_x','a_;_y'};
            pd.rel.out.sig_id = [40 10 30 20;44 11 33 22];
            pd.relsummary.data = struct();
            t.verifyEqual(psyrat_gamma_trt_draws(pd,2,1,'sig_id'),[30;33]);
            t.verifyEqual(psyrat_gamma_trt_draws(pd,1,2,'sig_id'),[20;22]);
            pd.rel.out.labels{2} = 'b_;_x';
            t.verifyEmpty(psyrat_gamma_trt_draws(pd,2,1,'sig_id'));
        end

        function criterionSetupKeepsDefaultAndExplicitCutoffs(t)
            pd = localFitCarrier();
            for key = ["missing" "zero" "entered"]
                prefs = localPrefs();
                prefs.view.plotcriterion = 0;
                prefs.view.tablecriterion = 1;
                cutoff = 0;
                if key == "missing"
                    prefs.view = rmfield(prefs.view,'criterioncutoff');
                elseif key == "entered"
                    cutoff = 3.12345678901234;
                    prefs.view.criterioncutoff = cutoff;
                end
                psyrat_startview_trt('psyrat_prefs',prefs,'psyrat_data',pd);
                setup = findall(groot,'Type','figure','Name','View Results Setup');
                t.assertNumElements(setup,1);
                localPress(t,setup,'Criterion Score',[]);
                criterion = findall(groot,'Type','figure','Name','Criterion Score Outputs Setup');
                t.assertNumElements(criterion,1);
                edit = findobj(criterion,'Style','edit');
                t.assertNumElements(edit,1);
                t.verifyEqual(str2double(edit.String),cutoff);
                words = localControlText(criterion);
                t.verifyTrue(any(contains(words,'Average Score (mu): Withheld')));
                t.verifyEqual(any(contains(words,'Criterion Cutoff (default 0)')),key == "missing");
                t.verifyFalse(any(contains(words,sprintf('%.4f',mean(pd.rel.out.mu)))));
                localPress(t,criterion,'Generate',[]);
                fig = localFigure(t,'Overall Criterion Dependability Summary');
                tab = findobj(fig,'Type','uitable');
                t.verifyEqual(tab.Data{1,3},cutoff);
                t.verifyEqual(tab.Data{1,5},'Withheld');
                [signal,err] = localScore(pd.rel.out,1,3,4,1);
                signal = signal+(pd.rel.out.mu-cutoff).^2;
                t.verifyEqual(tab.Data{1,6},mean(signal./(signal+err)),'AbsTol',1e-12);
                close all force;
            end
        end

        function legacyCriterionRecoversLocationAndDisclosesDefault(t)
            folder = localSaveFolder(t);
            pd = localFitCarrier();
            summary = localSummary(pd,1,3,1);
            summary.rel = rmfield(summary.rel,'analysis');
            summary.relsummary.data.g.e = rmfield(summary.relsummary.data.g.e,'mu');
            prefs = localPrefs();
            prefs.view = rmfield(prefs.view,'criterioncutoff');
            prefs.view.plotcriterion = 0;
            prefs.view.tablecriterion = 1;
            psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',summary,'analysis','trt');
            fig = localFigure(t,'Overall Criterion Dependability Summary');
            tab = findobj(fig,'Type','uitable');
            t.verifyEqual(tab.Data{1,5},'Withheld');
            t.verifyEqual(tab.Data{1,3},0);
            [signal,err] = localScore(pd.rel.out,1,3,4,1);
            signal = signal+pd.rel.out.mu.^2;
            t.verifyEqual(tab.Data{1,6},mean(signal./(signal+err)),'AbsTol',1e-12);
            file = fullfile(folder,'legacy-criterion.csv');
            localPress(t,fig,'Save Table',file);
            t.verifySubstring(fileread(file),'Criterion cutoff uses the fixed default of 0.');

            close all force;
            summary.rel.out = rmfield(summary.rel.out,'mu');
            psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',summary,'analysis','trt');
            fig = localFigure(t,'Overall Criterion Dependability Summary');
            tab = findobj(fig,'Type','uitable');
            t.verifyEqual(tab.Data{1,5},'Withheld (draws unavailable)');
            t.verifyTrue(isnan(tab.Data{1,6}));
        end

        function criterionTableKeepsDAndWithholdsMuInBothFormats(t)
            folder = localSaveFolder(t);
            pd = localFitCarrier();
            prefs = localPrefs();
            prefs.view.tablecriterion = 1;
            prefs.view.plotcriterion = 1;
            prefs.view.criterioncutoff = 4;
            psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',pd,'analysis','trt');
            fig = localFigure(t,'Overall Criterion Dependability Summary');
            tab = findobj(fig,'Type','uitable');
            [signal,err] = localScore(pd.rel.out,1,3,4,1);
            signal = signal + (pd.rel.out.mu-4).^2;
            draws = signal./(signal+err);
            t.verifyEqual(tab.Data{1,5},'Withheld');
            t.verifyEqual(tab.Data{1,6},mean(draws),'AbsTol',1e-12);
            plotFig = localFigure(t,'Criterion Dependability v');
            line = findobj(plotFig,'Type','line');
            t.assertNumElements(line,1);
            t.verifyEqual(line.YData(4),mean(draws),'AbsTol',1e-12);
            for ext = [".csv" ".xlsx"]
                cells = localVerifyExport(t,fig,fullfile(folder,"criterion"+ext),1);
                r = find(strcmp(cells(:,1),'Label'),1);
                t.verifyEqual(cells{r+1,5},'Withheld');
                t.verifyEqual(cells{r+1,6},mean(draws),'AbsTol',1e-12);
            end

            % The empty-retention diagnostic also used to export numeric mu.
            prefs.view.relvalue = .9999;
            prefs.view.plotcriterion = 0;
            close all force;
            psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',pd,'analysis','trt');
            fig = localFigure(t,'Overall Criterion Dependability Summary');
            file = fullfile(folder,'criterion-empty.csv');
            localPress(t,fig,'Save Table',file);
            txt = fileread(file);
            t.verifySubstring(txt,'Raw criterion reference');
            t.verifySubstring(txt,'mu=Withheld');
            t.verifyFalse(contains(txt,sprintf('mu=%.12g',mean(pd.rel.out.mu))));
        end

        function cachedCriterionMissingOrInvalidWidthKeepsPointAndDisclosesBounds(t)
            folder = localSaveFolder(t);
            pd = localFitCarrier();
            cached = localSummary(pd,1,3,1);
            prefs = localPrefs();
            prefs.view.criterioncutoff = 4;
            prefs.view.tablecriterion = 1;
            prefs.view.plotcriterion = 1;
            prefs.view.plotrelline = 2;
            [signal,err] = localScore(pd.rel.out,1,3,4,1);
            signal = signal + (pd.rel.out.mu-4).^2;
            point = mean(signal./(signal+err));
            variants = {'absent',[],'missing'; 'range',1.1,'invalid'; ...
                'empty',[],'missing'; 'string',"0.80",'invalid'; ...
                'array',[.8 .9],'invalid'; 'nonfinite',NaN,'invalid'; ...
                'complex',.8+.1i,'invalid'};
            for k = 1:size(variants,1)
                before = cached;
                if strcmp(variants{k,1},'absent')
                    before.relsummary = rmfield(before.relsummary,'ciperc');
                else
                    before.relsummary.ciperc = variants{k,2};
                end
                psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',before,'analysis','trt');
                fig = localFigure(t,'Overall Criterion Dependability Summary');
                tab = findobj(fig,'Type','uitable');
                t.verifyEqual(tab.Data{1,5},'Withheld');
                t.verifyEqual(tab.Data{1,6},point,'AbsTol',1e-12);
                t.verifyTrue(all(isnan(cell2mat(tab.Data(1,7:8)))));
                note = ['cached credible interval width is ' variants{k,3}];
                t.verifyTrue(any(contains(localControlText(fig),note)));

                plotFig = localFigure(t,'Criterion Dependability v');
                curve = findobj(plotFig,'Type','line');
                t.assertNumElements(curve,1);
                t.verifyEqual(curve.YData(4),point,'AbsTol',1e-12);
                t.verifyTrue(any(contains(string(curve.Parent.Title.String),note)));

                % The absent and out-of-range witnesses exercise both writers.
                if k <= 2
                    for ext = [".csv" ".xlsx"]
                        cells = localVerifyExport(t,fig,fullfile(folder,string(variants{k,1})+ext),1);
                        r = find(strcmp(cells(:,1),'Label'),1);
                        header = string(cells(1:r-1,1));
                        header = header(~ismissing(header));
                        t.verifyTrue(any(contains(header,note)));
                        t.verifyFalse(any(startsWith(header,'Credible interval:')));
                        t.verifyEqual(cells{r+1,6},point,'AbsTol',1e-12);
                        t.verifyTrue(all(cellfun(@(v) isempty(v) || ...
                            (isscalar(v) && ismissing(v)),cells(r+1,7:8))));
                    end
                end
                close all force;
            end
        end

        function cachedCriterionRequestedBoundsDoNotBecomePointCurves(t)
            pd = localSummary(localFitCarrier(),1,3,1);
            pd.relsummary = rmfield(pd.relsummary,'ciperc');
            prefs = localPrefs();
            prefs.view.tablecriterion = 0;
            prefs.view.plotcriterion = 1;
            limits = {'Lower Limit','Point Estimate','Upper Limit'};
            for selection = [1 3]
                prefs.view.plotrelline = selection;
                psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',pd,'analysis','trt');
                fig = localFigure(t,'Criterion Dependability v');
                curve = findobj(fig,'Type','line');
                t.assertNumElements(curve,1);
                t.verifyTrue(all(isnan(curve.YData)));
                t.verifySubstring(fig.Name,[limits{selection} ' Unavailable']);
                labels = string(curve.Parent.Title.String);
                t.verifyTrue(any(contains(labels,'Select Point Estimate to view criterion D.')));
                close all force;
            end
        end

        function freshDefaultAndSelectedWidthsStillIssueCriterionBounds(t)
            folder = localSaveFolder(t);
            fit = localFitCarrier();
            prefs = localPrefs();
            prefs.view.criterioncutoff = 4;
            prefs.view.tablecriterion = 1;
            prefs.view.plotcriterion = 1;
            prefs.view.plotrelline = 3;
            [signal,err] = localScore(fit.rel.out,1,3,4,1);
            signal = signal + (fit.rel.out.mu-4).^2;
            draws = signal./(signal+err);
            for mode = ["default" "selected" "cached"]
                pd = fit;
                width = .95;
                if mode == "selected"
                    width = .8;
                    pd.relsummary = struct('ciperc',width);
                elseif mode == "cached"
                    width = .8;
                    pd = localSummary(pd,1,3,1);
                end
                psyrat_criterionfigures('psyrat_prefs',prefs,'psyrat_data',pd,'analysis','trt');
                fig = localFigure(t,'Overall Criterion Dependability Summary');
                tab = findobj(fig,'Type','uitable');
                bounds = quantile(draws,[(1-width)/2 (1+width)/2]);
                t.verifyEqual(cell2mat(tab.Data(1,6:8)),[mean(draws) bounds],'AbsTol',1e-12);
                plotFig = localFigure(t,'Criterion Dependability v');
                curve = findobj(plotFig,'Type','line');
                t.verifyEqual(curve.YData(4),bounds(2),'AbsTol',1e-12);
                file = fullfile(folder,mode+".csv");
                localPress(t,fig,'Save Table',file);
                text = fileread(file);
                t.verifySubstring(text,sprintf('Credible interval: %g%%',100*width));
                t.verifyFalse(contains(text,'cached credible interval width'));
                close all force;
            end
        end
    end
end

function pd = localFitCarrier()
% Six deterministic joint rows, converted exactly as the Gamma 5 fit is.
alpha = log([4;4.2;4.8;5.0;5.3;5.8]);
person = [.28;.34;.37;.32;.40;.30];
logNuSd = .16;
rho = .4;
vc = psyrat_gamma_varcomps_trt(alpha,person,.22,.12,.10,.08,.07, ...
    18,logNuSd,rho.*person.*logNuSd);
out = struct('mu',vc.mu_bar,'sig_id',sqrt(vc.sigma_p2), ...
    'sig_occ',sqrt(vc.sigma_o2),'sig_trl',sqrt(vc.sigma_t2), ...
    'sig_occxid',sqrt(vc.sigma_po2),'sig_trlxid',sqrt(vc.sigma_pt2), ...
    'sig_trlxocc',sqrt(vc.sigma_ot2),'sig_err',sqrt(vc.sigma_res2), ...
    'labels',{{'measure'}},'gamma_disp',struct('s_v',repmat(logNuSd,size(person)), ...
        'rho_pv',repmat(rho,size(person)),'disp_factor',exp(.5*logNuSd^2-2*rho.*person.*logNuSd)));
id = repelem({'p1';'p2';'p3';'p4'},12);
time = repmat(repelem({'v1';'v2';'v3'},4),4,1);
meas = 3 + (1:48)'/25;
pd = struct('ver','test','proc',struct('measheader','meas','interactive',false));
pd.rel = struct('analysis','trt','family','gamma','gammascale',1, ...
    'groups','none','events','none','time',{{'v1';'v2';'v3'}}, ...
    'data',table(id,meas,time),'out',out,'filename','g05_fixture', ...
    'nchains',2,'niter',6);
end

function pd = localDifferenceCarrier()
% Analysis 10 with six joint draws: 2 x 2 covariances of the two events per block.
scale = 1 + .2*(1:6)';
block = @(a,b,r) num2cell(scale.^2.*cat(3,[a^2 r*a*b],[r*a*b b^2]));
out = struct('id_varcov',{{block(.9,1.1,.5)}},'tid_varcov',{{block(.3,.4,.2)}}, ...
    'oid_varcov',{{block(.2,.3,.1)}},'trl_varcov',{{block(.2,.1,0)}}, ...
    'occ_varcov',{{block(.3,.2,.4)}},'to_varcov',{{block(.1,.2,0)}}, ...
    'b_sigma',{{num2cell(log(scale.*[1.1 1.3]))}},'elabels',{{{'e1';'e2'}}},'glabels',{{{'none'}}});
[~,time,person,event] = ndgrid(1:4,1:3,1:5,1:2);
data = table(compose('p%d',person(:)),(1:numel(time))'/50,compose('e%d',event(:)),compose('v%d',time(:)), ...
    'VariableNames',{'id','meas','event','time'});
pd = struct('ver','test','proc',struct('measheader','meas','interactive',false));
pd.rel = struct('analysis','trt_diff','family','gamma','gammascale',2,'diffrescor',1, ...
    'groups','none','events',{{'e1';'e2'}},'time',{{'v1';'v2';'v3'}}, ...
    'data',data,'out',out,'filename','g10_fixture','nchains',2,'niter',6);
end

function pd = localDifferenceSummary(pd,gcoeff,definition)
pd = psyrat_relsummary('psyrat_data',pd,'analysis','trt_diff','gcoeff',gcoeff, ...
    'diffgcoeff',gcoeff,'reltype',definition,'relcutoff',.1,'meascutoff',2, ...
    'relcentmeas',1,'CI',.8,'interactive',false,'noccmode',1);
end

function pd = localSummary(pd,gcoeff,definition,visits)
pd = psyrat_relsummary('psyrat_data',pd,'analysis','trt','gcoeff',gcoeff, ...
    'reltype',definition,'relcutoff',.1,'meascutoff',2,'relcentmeas',1, ...
    'CI',.8,'interactive',false,'noccmode',2,'nocc',visits);
end

function prefs = localPrefs()
prefs = psyrat_defaults();
prefs.view.relvalue = .1;
prefs.view.gcoeff = 1;
prefs.view.reltype = 3;
prefs.view.ntrials = 8;
prefs.view.meascutoff = 2;
prefs.view.relcentmeas = 1;
prefs.view.plotrel = 0;
prefs.view.ploticc = 0;
prefs.view.plotrelline = 2;
prefs.view.inctrltable = 0;
prefs.view.overalltable = 0;
prefs.view.showstddevt = 1;
prefs.view.showstddevf = 0;
end

function [signal,errorVar] = localScore(out,kind,definition,n,k)
% Independent weighting table in component order P,O,T,PO,PT,OT,R.
V = [out.sig_id out.sig_occ out.sig_trl out.sig_occxid ...
    out.sig_trlxid out.sig_trlxocc out.sig_err].^2;
universe = [1 0 0 1/k 0 0 0; 1 0 0 0 1/n 0 0; 1 0 0 0 0 0 0];
errors = [0 0 0 0 1/n 0 1/(n*k); 0 0 0 1/k 0 0 1/(n*k); ...
          0 0 0 1/k 1/n 0 1/(n*k)];
absolute = [0 0 1/n 0 0 1/(n*k) 0; 0 1/k 0 0 0 1/(n*k) 0; ...
            0 1/k 1/n 0 0 1/(n*k) 0];
signal = V*universe(definition,:)';
errorVar = V*(errors(definition,:) + (kind == 1)*absolute(definition,:))';
end

function text = localCI(draws,width)
edge = (1-width)/2;
q = quantile(draws,[edge 1-edge]);
text = sprintf('Withheld CI [%0.2f %0.2f]',q);
end

function fig = localFigure(t,heading)
fig = findall(groot,'Type','figure','Tag','psyrat_output');
fig = fig(arrayfun(@(h) startsWith(h.Name,heading),fig));
t.assertNumElements(fig,1,heading);
end

function words = localControlText(fig)
controls = findall(fig,'Style','text');
words = strings(0,1);
for k = 1:numel(controls)
    lines = string(controls(k).String);
    words = [words; lines(:)]; %#ok<AGROW>
end
end

function folder = localSaveFolder(t)
folder = tempname;
mkdir(folder);
t.addTeardown(@() rmdir(folder,'s'));
fid = fopen(fullfile(folder,'uiputfile.m'),'w');
fprintf(fid,'%s\n','function [name,folder,idx] = uiputfile(varargin)', ...
    'global PSYRAT_G05_SAVE', '[folder,n,e]=fileparts(PSYRAT_G05_SAVE);', ...
    'name=[n e]; folder=[char(folder) filesep]; name=char(name); idx=1;', 'end');
fclose(fid);
addpath(folder,'-begin');
rehash;
t.addTeardown(@() rmpath(folder));
end

function localPress(t,fig,label,file)
if ~isempty(file)
    global PSYRAT_G05_SAVE
    PSYRAT_G05_SAVE = char(file);
end
buttons = findall(fig,'Style','pushbutton');
buttons = buttons(arrayfun(@(h) any(contains(string(h.String),label)),buttons));
t.assertNumElements(buttons,1,label);
cb = buttons.Callback;
feval(cb{1},buttons,[],cb{2:end});
end

function cells = localVerifyExport(t,fig,file,n)
localPress(t,fig,'Save Table',file);
t.assertTrue(isfile(file),char(file));
if endsWith(file,'.csv')
    cells = readcell(file,'Delimiter',',','NumHeaderLines',0);
else
    cells = readcell(file);
end
r = find(strcmp(cells(:,1),'Label'),1);
t.assertNotEmpty(r,char(file));
t.verifyEqual(nnz(contains(string(cells(r+1,:)),'Withheld')),n);
t.verifyTrue(any(contains(string(cells(:,1)),'posterior means are infinite')));
end

function bytes = filereadBytes(file)
fid = fopen(file,'r');
guard = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,Inf,'*uint8');
end
