classdef TestGammaDynamicTwoFacetPresentation < PsyRATTestBase
    %End-to-end presentation contract: current target, counts, maturity,
    %participant invariance, and negative controls for older designs.
    methods (Test)
        function testScopedEvidenceFollowsOutputAndAnalysis(t)
            for subject = [false true]
                pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n2');
                r = psyrat_report(pd,'ngrid',3,'nocc',6);
                evidence = r.gamma_difftrt_output_evidence;
                t.verifySubstring(evidence.group_g,'population-marginal group G');
                t.verifySubstring(evidence.group_g,'-1.5, 0 and +1.5');
                t.verifySubstring(evidence.design,'50 trials per event per occasion');
                t.verifySubstring(evidence.design,'400 simulated data sets');
                t.verifySubstring(evidence.d,'group D averaged 0.55 for a planted 0.43');
                t.verifySubstring(evidence.d,'0.61 for a planted 0.66');
                t.verifySubstring(evidence.d,'60% and 32% of the data sets');
                t.verifyEqual(isfield(evidence,'participant_mean_g'),subject);
                if subject
                    t.verifySubstring(evidence.participant_mean_g,'Individual G accuracy');
                end
                for line = reshape(struct2cell(evidence),1,[])
                    t.verifyEqual(nnz(strcmp(r.provenance,line{1})),1);
                end
            end
        end
        function testPlotCaptionIsSpecificToTheCoefficient(t)
            pd = dataFixture(true);
            summary = psyrat_dynrel_summary(pd.rel,'ngrid',3);
            for coeff = 1:2
                fig = psyrat_dynrelplot(summary,'gcoeff',coeff);
                caption = findall(fig,'Tag','psyrat_gamma_difftrt_caption');
                label = strjoin(string(caption.String),' ');
                t.verifyEqual(contains(label,'group D averaged 0.55'),coeff==1);
                t.verifyEqual(contains(label,'population-marginal group G'),coeff==2);
                button = findall(fig,'String','Save figure (PNG/PDF)');
                t.verifyGreaterThan(caption.Position(1)*fig.Position(3), ...
                    sum(button.Position([1 3])),'The save button covers the start of the caption.');
                close(fig);
            end
        end
        function testForeignAndDamagedStampsGetNoScopedEvidence(t)
            pd = dataFixture(false);
            t.assertNotEmpty(psyrat_gamma_difftrt_output_evidence(pd.rel));
            other = pd.rel;
            other.family = 'gaussian';
            t.verifyEmpty(psyrat_gamma_difftrt_output_evidence(other));
            other = pd.rel;
            other.analysis = 'ic_dynrel_trt';
            t.verifyEmpty(psyrat_gamma_difftrt_output_evidence(other));
            other = pd.rel;
            other.out.gamma_difftrt_target.version = 99;
            t.verifyEmpty(psyrat_gamma_difftrt_output_evidence(other));
            other.out = rmfield(other.out,'gamma_difftrt_target');
            t.verifyEmpty(psyrat_gamma_difftrt_output_evidence(other));
        end
        function testLegacyStampReopensWithoutAssigningMaturity(t)
            pd = dataFixture(true);
            historical = pd.rel.out.gamma_difftrt_target;
            historical.version = 1;
            historical.maturity = 'development_only';
            pd.rel.out.gamma_difftrt_target = historical;
            report = psyrat_report(pd,'ngrid',3);
            t.verifyEqual(report.gamma_difftrt_target.version,2);
            t.verifyFalse(isfield(report.gamma_difftrt_target,'maturity'));
            t.verifyEqual(pd.rel.out.gamma_difftrt_target,historical);
            t.verifySubstring(report.gamma_difftrt_output_evidence.d,'group D averaged 0.55');
            t.verifyFalse(any(contains(string(report.provenance),'Development-only')));
            pd.rel.out.gamma_difftrt_target.maturity = 'supported';
            t.verifyError(@() psyrat_gamma_difftrt_target(pd.rel),'dynrel:gammadifftrttarget');
            pd.rel.out.gamma_difftrt_target.version = 2;
            t.verifyError(@() psyrat_gamma_difftrt_target(pd.rel),'dynrel:gammadifftrttarget');
        end
        function testOccasionPriorNoticeFollowsSelectedDUniverse(t)
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(true,'n2');
            for rt = [1 2 3]
                summary = psyrat_dynrel_summary(pd.rel,'ngrid',3,'nocc',6,'reltype',rt);
                for coeff = [1 2]
                    fig = psyrat_dynrelplot(summary,'gcoeff',coeff);
                    tag = findall(fig,'Tag','psyrat_d_occasion_notice');
                    t.verifyEqual(~isempty(tag),coeff == 1 && rt ~= 1);
                    if ~isempty(tag)
                        t.verifySubstring(strjoin(string(tag.String),' '),'Only two occasions were fitted');
                    end
                    close(fig);
                end
            end
        end
        function testReportOverrideHasOneUnambiguousSurfaceTarget(t)
            pd = dataFixture(true);
            before = numel(findall(0,'Type','figure'));
            a = psyrat_report(pd,'ngrid',3,'nocc',4);
            b = psyrat_report(pd,'ngrid',3,'nocc',4,'surface_target','typical_person');
            t.verifyEqual(numel(findall(0,'Type','figure')),before);
            t.verifyEqual(b.gamma_difftrt_target.surface_target,'typical_person');
            t.verifySubstring(b.estimand_note,'typical-person observation variance');
            t.verifyFalse(contains(b.estimand_note,'population-marginal observation variance'));
            t.verifyFalse(contains(strjoin(b.provenance,' '),'Surface:'));
            t.verifyEqual(a.tables.ssrel,b.tables.ssrel);
            t.verifyEqual(b.tables.ssrel.nocc_projection,4*ones(3,1));
            t.verifyNotEqual(a.tables.surface,b.tables.surface);
            t.verifyEqual(b.tables.surface.(matlab.lang.makeValidName('n trials event 1')),3*ones(3,1));
            t.verifyEqual(b.tables.surface.(matlab.lang.makeValidName('n trials event 2')),7*ones(3,1));
            t.verifyEqual(b.tables.surface.(matlab.lang.makeValidName('n occasions')),4*ones(3,1));
        end
        function testObservedOccasionsAreDisclosedByStratum(t)
            pd=dataFixture(true); fields=fieldnames(pd.rel.out);
            for k=1:numel(fields)
                value=pd.rel.out.(fields{k});
                if iscell(value); pd.rel.out.(fields{k})=value(:,[1 1]); end
            end
            pd.rel.out.labels={'G1','G2'}; pd.rel.out.glabels={'G1','G2'};
            pd.rel.out.ntrials=[5 5]; pd.rel.out.ntrials_ev=[3 3;7 7];
            pd.rel.out.nocc=[2 4];
            pd.rel.out.ssinfo{1}.occs1(:)=2; pd.rel.out.ssinfo{1}.occs2(:)=2;
            report=psyrat_report(pd,'ngrid',3,'nocc','observed');
            t.verifySubstring(report.estimand_note,'occasion n'' by stratum: G1: 2, G2: 4');
            t.verifyEqual(report.tables.ssrel.nocc_projection,[2*ones(3,1);4*ones(3,1)]);
            one=psyrat_report(pd,'ngrid',3);
            t.verifyEqual(one.tables.ssrel.nocc_projection,ones(6,1));
            t.verifyEqual(one.tables.ssrel.occs1,[2*ones(3,1);4*ones(3,1)]);
            t.verifySubstring(one.estimand_note,'Observed occs1/occs2 are descriptive only');
        end
        function testExportHeaderFollowsCurrentTarget(t)
            pd = dataFixture(true); folder=tempname; mkdir(folder);
            cleanup=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
            report=psyrat_report(pd,'ngrid',3,'nocc',4,'surface_target','typical_person',...
                'outdir',folder,'format','.csv');
            t.assertNotEmpty(report.files);
            for k=1:numel(report.files)
                body=fileread(report.files{k});
                t.verifySubstring(body,'typical-person observation variance');
                t.verifyFalse(contains(body,'Development-only'));
                t.verifySubstring(body,'nested shared ordinal trial');
                t.verifyEqual(count(body,'population-marginal group G'),1);
                t.verifyEqual(count(body,'group D averaged 0.55'),1);
                t.verifyFalse(contains(body,'population-marginal observation variance'));
            end
        end
        function testPlotStoresActualTargetCountsAndCaption(t)
            pd=dataFixture(true);
            s=psyrat_dynrel_summary(pd.rel,'ngrid',3,'nocc',4,'surface_target','typical_person');
            f=psyrat_dynrelplot(s,'gcoeff',2);
            t.verifyEqual(f.UserData.dynrel.surface_target,'typical_person');
            t.verifyEqual(f.UserData.dynrel.strata.obs_ev,[3 7]);
            t.verifyEqual(f.UserData.dynrel.strata.nocc,4);
            cap=findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.assertNumElements(cap,1);
            label=strjoin(string(cap.String),' ');
            t.verifyTrue(contains(label,'population mean components'));
            t.verifyTrue(contains(label,'typical-person observation variance'));
            t.verifyFalse(contains(label,'Development-only'));
            titles=findall(f,'Type','axes');
            titletext=string(titles(1).Title.String);
            t.verifyTrue(contains(titletext,"n'=3/7"));
            t.verifyTrue(contains(titletext,'occ=4'));
            preview=getenv('PSYRAT_GAMMA_PRESENTATION_PREVIEW');
            if ~isempty(preview); exportgraphics(f,preview,'Resolution',130); end
        end
        function testViewerTargetSwitchAndSubjectTable(t)
            pd=dataFixture(true);
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig=findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            banner = findobj(fig,'Tag','psyrat_gamma_difftrt_output_evidence');
            t.assertNumElements(banner,1);
            t.verifySubstring(strjoin(string(banner.String),' '),'population-marginal group G');
            choice=findobj(fig,'Tag','psyrat_dynrel_estimand');
            t.verifyEqual(choice.Enable,'on');
            t.verifySubstring(choice.String{2},'observation variance');
            a=fire(t,fig,'Plot reliability surface');
            t.verifyEqual(a.UserData.dynrel.surface_target,'population_marginal');
            choice.Value=2;
            b=fire(t,fig,'Plot reliability surface');
            t.verifyEqual(b.UserData.dynrel.surface_target,'typical_person');
            t.verifyNotEqual(a.UserData.summary.strata.G.pt,b.UserData.summary.strata.G.pt);
            choice.Value=1;
            again=fire(t,fig,'Plot reliability surface');
            t.verifyEqual(again.UserData.summary.strata.G.pt,a.UserData.summary.strata.G.pt);
            tablefig=fire(t,fig,'Show per-participant table');
            note=findobj(tablefig,'Tag','psyrat_dynrel_subject_target_note');
            t.assertNumElements(note,1);
            t.verifySubstring(note.String,'group D averaged 0.55');
            t.verifySubstring(note.String,'not a fully person-conditioned decomposition');
        end
        function testMalformedAndForeignStampsNeverProduceNewLabels(t)
            pd=dataFixture(true); bad=pd;
            bad.rel.out.gamma_difftrt_target.surface_target='unknown';
            t.verifyEmpty(psyrat_gamma_difftrt_lines(bad.rel.out,true));
            t.verifyFalse(contains(strjoin(psyrat_provenance_lines(bad),' '),'Gamma dynamic two-facet difference:'));
            bad=pd; bad.rel.analysis='ic_dynrel';
            t.verifyFalse(contains(strjoin(psyrat_provenance_lines(bad),' '),'Gamma dynamic two-facet difference:'));
            bad=pd; bad.rel.analysis='ic_diff_dynrel_trt';
            t.verifyFalse(contains(strjoin(psyrat_provenance_lines(bad),' '),'Gamma dynamic two-facet difference:'));
            bad=pd; bad.rel.gammascale=1;
            t.verifyFalse(contains(strjoin(psyrat_provenance_lines(bad),' '),'Gamma dynamic two-facet difference:'));
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',bad);
            fig=findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            choice=findobj(fig,'Tag','psyrat_dynrel_estimand');
            t.verifyEqual(choice.Enable,'off');
            t.verifyEmpty(findobj(fig,'Tag','psyrat_dynrel_restriction_note'));
        end
        function testLegacyPriorTailOmissionKeepsDefaultProvenance(t)
            p=psyrat_default_priors(); p.gamma=rmfield(p.gamma,'dynamic_trt_tail_scale');
            designs={'gaussian','ic_diff_dynrel_trt'; ...
                'gamma','ic_diff_dynrel_sserrvar_trt_rescor'};
            for k=1:size(designs,1)
                r=struct('family',designs{k,1},'analysis',designs{k,2},'priors',p);
                lines=psyrat_provenance_lines(struct('rel',r));
                t.verifyTrue(any(strcmp(lines,'Priors: PsyRAT defaults')));
            end
        end
        function testLegacyPriorNormalizationDoesNotHideChanges(t)
            p=psyrat_default_priors(); p.gamma=rmfield(p.gamma,'dynamic_trt_tail_scale');
            changed=p; changed.gamma.b=changed.gamma.b+1;
            unknown=p; unknown.gamma.unrecognized_prior=1;
            differentTail=p; differentTail.gamma.dynamic_trt_tail_scale=2;
            for value={changed,unknown,differentTail}
                r=struct('family','gamma','analysis','ic_diff_dynrel_sserrvar_trt_rescor', ...
                    'priors',value{1});
                lines=psyrat_provenance_lines(struct('rel',r));
                t.verifyTrue(any(startsWith(lines,'Priors: custom')));
                t.verifyFalse(any(strcmp(lines,'Priors: PsyRAT defaults')));
            end
        end
        function testNewGammaPriorTailMustBeExplicitlyRecorded(t)
            p=psyrat_default_priors(); missing=p;
            missing.gamma=rmfield(missing.gamma,'dynamic_trt_tail_scale');
            %Since ruling R2 a result under today's defaults also stores its
            %data-derived intercept prior centers.
            stored=struct('mu_prior_center',[2;1.8],'log_sigma_prior_center',[0.9;0.7]);
            for design={'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}
                r=struct('family','gamma','analysis',design{1},'gammascale',2,'priors',p,'out',stored);
                t.verifyTrue(any(strcmp(psyrat_provenance_lines(struct('rel',r)), ...
                    'Priors: PsyRAT defaults')));
                for value={missing,rmfield(p,'gamma')}
                    r.priors=value{1};
                    t.verifyFalse(any(strcmp(psyrat_provenance_lines(struct('rel',r)), ...
                        'Priors: PsyRAT defaults')));
                end
                %Fixed centers (no stored centers) are not today's defaults.
                r.priors=p; r.out=struct();
                t.verifyFalse(any(strcmp(psyrat_provenance_lines(struct('rel',r)), ...
                    'Priors: PsyRAT defaults')));
            end
        end
        function testOccasionSdPriorIsRecordedInProvenance(t)
            % Ruling R1: the fitted occasion-SD core is named in the provenance
            % of a new analysis-15/16 result.
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            pd.rel.out.mu_prior_center=[2.079442;1.791759];
            pd.rel.out.log_sigma_prior_center=[0.9808298;0.6931472];
            lines=psyrat_provenance_lines(pd);
            t.verifyTrue(any(strcmp(lines,'Priors: PsyRAT defaults')));
            t.verifyTrue(any(startsWith(lines,'Occasion SD prior (both events): half-normal(0, 0.15) core')));
            t.verifyTrue(any(startsWith(lines,'Log-scale SD prior:') & contains(lines,'except the two occasion SDs')));
        end
        function testResultSavedBeforeTheOccasionRulingKeepsItsOwnPriorText(t)
            % A 15/16 result fitted under the earlier half-t core must not be
            % described with the new prior, and must not print as defaults.
            pd=dataFixture(true); p=psyrat_default_priors();
            for name={'dynamic_trt_occ_sd_family','dynamic_trt_occ_sd_scale'}
                if isfield(p.gamma,name{1}), p.gamma=rmfield(p.gamma,name{1}); end
            end
            pd.rel.priors=p;
            lines=psyrat_provenance_lines(pd);
            t.verifyFalse(any(strcmp(lines,'Priors: PsyRAT defaults')));
            t.verifyFalse(any(startsWith(lines,'Occasion SD prior')));
            t.verifyTrue(any(startsWith(lines,'Log-scale SD prior: half-Student-t(3) core times')));
        end
        function testOlderDesignsWithoutTheNewFieldsStayDefault(t)
            % Results of other designs saved before the new default fields
            % existed are still at their defaults.
            p=psyrat_default_priors();
            for name={'dynamic_trt_tail_scale','dynamic_trt_occ_sd_family','dynamic_trt_occ_sd_scale'}
                if isfield(p.gamma,name{1}), p.gamma=rmfield(p.gamma,name{1}); end
            end
            designs={'gaussian','ic_diff_dynrel_trt';'gamma','ic_diff_dynrel_sserrvar_trt_rescor';'gamma','ic_dynrel'};
            for k=1:size(designs,1)
                r=struct('family',designs{k,1},'analysis',designs{k,2},'priors',p);
                t.verifyTrue(any(strcmp(psyrat_provenance_lines(struct('rel',r)),'Priors: PsyRAT defaults')));
            end
        end
        function testInterceptPriorCentersAreRecordedInProvenance(t)
            % Ruling R2: the data-derived centers a fit used are named.
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            pd.rel.out.mu_prior_center=[2.079442;1.791759];
            pd.rel.out.log_sigma_prior_center=[0.9808298;0.6931472];
            lines=psyrat_provenance_lines(pd);
            hit=lines(startsWith(lines,'Intercept prior centers (data-derived'));
            t.assertNumElements(hit,1);
            t.verifySubstring(hit{1},'log mean 2.079442 and 1.791759');
            t.verifySubstring(hit{1},'log residual SD 0.9808298 and 0.6931472');
            t.verifySubstring(hit{1},'events A and B');
            t.verifyFalse(contains(hit{1},'stratum'));
        end
        function testInterceptPriorCentersArePrintedForEachStratum(t)
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            pd.rel.out.labels={'G1','G2'}; pd.rel.out.glabels={'G1','G2'};
            pd.rel.out.mu_prior_center=[2.079442 3.5;1.791759 3.25];
            pd.rel.out.log_sigma_prior_center=[0.9808298 2.4;0.6931472 2.15];
            lines=psyrat_provenance_lines(pd);
            hit=lines(startsWith(lines,'Intercept prior centers (data-derived'));
            t.assertNumElements(hit,2);
            t.verifySubstring(hit{1},'stratum G1'); t.verifySubstring(hit{2},'stratum G2');
            t.verifySubstring(hit{1},'log mean 2.079442 and 1.791759');
            t.verifySubstring(hit{2},'log mean 3.5 and 3.25');
            t.verifySubstring(hit{2},'log residual SD 2.4 and 2.15');
        end
        function testResultWithoutStoredCentersNamesItsFixedCenters(t)
            % A result fitted before ruling R2 used the fixed centers recorded
            % in its priors and stores no data-derived ones. It must say so,
            % and it is not a result under today's defaults.
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            pd.rel.priors.gamma.mu_center=log(5.5); %the default of that time
            pd.rel.priors.gamma.sigma_center=log(5.5)+0.5*log(2/18);
            lines=psyrat_provenance_lines(pd);
            t.verifyFalse(any(startsWith(lines,'Intercept prior centers (data-derived')));
            hit=lines(startsWith(lines,'Intercept prior centers (fixed'));
            t.assertNumElements(hit,1);
            t.verifySubstring(hit{1},'log mean 1.70475');
            t.verifySubstring(hit{1},'log residual SD 0.606136');
            t.verifyFalse(any(strcmp(lines,'Priors: PsyRAT defaults')));
        end
        function testResultWithoutStoredCentersOrPriorsPrintsNoCenterLine(t)
            pd=dataFixture(true);
            if isfield(pd.rel,'priors'), pd.rel=rmfield(pd.rel,'priors'); end
            lines=psyrat_provenance_lines(pd);
            t.verifyFalse(any(startsWith(lines,'Intercept prior centers')));
        end
        function testMalformedStoredCentersNeverBreakProvenance(t)
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            for bad={'text',[1 2 3],{1;2},[NaN;1],[]}
                pd.rel.out.mu_prior_center=bad{1}; pd.rel.out.log_sigma_prior_center=[1;2];
                lines=psyrat_provenance_lines(pd);
                t.verifyFalse(any(startsWith(lines,'Intercept prior centers')));
                t.verifyTrue(any(startsWith(lines,'Occasion SD prior')));
            end
        end
        function testStoredCentersChangeNoSummaryNumber(t)
            % The centers are a record of the fitted prior. No calculator reads
            % them, so a result with and without them gives the same tables.
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            base=psyrat_report(pd,'ngrid',3);
            pd.rel.out.mu_prior_center=[2.079442;1.791759];
            pd.rel.out.log_sigma_prior_center=[0.9808298;0.6931472];
            stored=psyrat_report(pd,'ngrid',3);
            t.verifyEqual(stored.tables,base.tables);
        end
        function testOlderGaussianReportAndPlotHaveNoNewCarrier(t)
            pd=PsyRATTestDataFactory.makeDynrelSubjNondiffSummaryData();
            report=psyrat_report(pd,'ngrid',3);
            t.verifyFalse(isfield(report,'gamma_difftrt_target'));
            s=psyrat_dynrel_summary(pd.rel,'ngrid',3);
            f=psyrat_dynrelplot(s);
            t.verifyEmpty(findall(f,'Tag','psyrat_gamma_difftrt_caption'));
            t.verifyEmpty(f.UserData);
        end
        function testFewOccasionNoticeBelowFiveForAnalyses15And16(t)
            % Failed before the few-occasion notice was added: no provenance line started with 'Few occasions' (the 5-level arms passed).
            prefix='Few occasions (Gamma analyses 15/16 only): this result has';
            for subject=[false true]
                for n=[2 4 5]
                    pd=dataFixture(subject); pd.rel.out.nocc=n;
                    lines=psyrat_provenance_lines(pd);
                    hit=lines(contains(lines,'Few occasions'));
                    what=sprintf('%s, %d occasion levels',pd.rel.analysis,n);
                    if n<5
                        t.verifyNumElements(hit,1,what);
                        if isscalar(hit)
                            t.verifyTrue(startsWith(hit{1},prefix),what);
                            t.verifySubstring(hit{1},sprintf('%d occasion level(s)',n),what);
                            t.verifySubstring(hit{1},'prior for the occasion SDs',what);
                            %A single-stratum result names no stratum.
                            t.verifyFalse(contains(hit{1},'stratum'),what);
                        end
                    else
                        t.verifyEmpty(hit,what);
                    end
                end
            end
            %An integer-typed count is read like a double one.
            pd=dataFixture(true); pd.rel.out.nocc=int32(3);
            lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
            t.verifyNumElements(hit,1,'int32(3)');
            if isscalar(hit)
                t.verifySubstring(hit{1},'3 occasion level(s)','int32(3)');
                t.verifyFalse(contains(hit{1},'stratum'),'int32(3)');
            end
        end
        function testFewOccasionNoticeNamesOnlyStrataBelowFive(t)
            % Failed before the few-occasion notice was added: no 'Few occasions' line existed (the all-five arm passed).
            pd=dataFixture(true); pd.rel.out.labels={'G1','G2'}; pd.rel.out.glabels={'G1','G2'};
            pd.rel.out.nocc=[5 2];
            lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
            t.verifyNumElements(hit,1,'[5 2]');
            if isscalar(hit)
                t.verifySubstring(hit{1},'2 occasion level(s) in stratum G2');
                t.verifyFalse(contains(hit{1},'stratum G1'));
            end
            pd.rel.out.nocc=[3 4];
            lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
            t.verifyNumElements(hit,1,'[3 4]');
            if isscalar(hit)
                t.verifySubstring(hit{1},'3 occasion level(s) in stratum G1; 4 occasion level(s) in stratum G2');
            end
            pd.rel.out.nocc=[5 12];
            lines=psyrat_provenance_lines(pd);
            t.verifyFalse(any(contains(lines,'Few occasions')),'[5 12]');
            %A stratum with no glabels entry falls back to its index.
            pd.rel.out.glabels={'G1'}; pd.rel.out.nocc=[5 2];
            lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
            t.verifyNumElements(hit,1,'glabels shorter than the strata');
            if isscalar(hit)
                t.verifySubstring(hit{1},'2 occasion level(s) in stratum 2');
                t.verifyFalse(contains(hit{1},'stratum G1'));
            end
            %An empty label, or one that cannot be converted to text, also falls
            %back to the index and does not silence the notice.
            for label={'',struct('a',1)}
                pd.rel.out.glabels={'G1',label{1}}; pd.rel.out.nocc=[5 2];
                what=sprintf('second label of class %s',class(label{1}));
                lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
                t.verifyNumElements(hit,1,what);
                if isscalar(hit)
                    t.verifySubstring(hit{1},'2 occasion level(s) in stratum 2',what);
                    t.verifyFalse(contains(hit{1},'stratum G1'),what);
                end
            end
            %A column vector is read like a row vector.
            pd.rel.out.glabels={'G1','G2'}; pd.rel.out.nocc=[2;7];
            lines=psyrat_provenance_lines(pd); hit=lines(contains(lines,'Few occasions'));
            t.verifyNumElements(hit,1,'[2;7]');
            if isscalar(hit)
                t.verifySubstring(hit{1},'2 occasion level(s) in stratum G1','[2;7]');
                t.verifyFalse(contains(hit{1},'stratum G2'),'[2;7]');
            end
            %A count with fewer entries than the stored strata cannot be
            %attributed to them, so no notice is printed (since G160 the header
            %says instead that the check is unavailable; see
            %TestGammaDifftrtFewOccasionNotices).
            pd.rel.out.nocc=2;
            lines=psyrat_provenance_lines(pd);
            t.verifyFalse(any(contains(lines,'Few occasions')),'scalar count, two labels');
        end
        function testMalformedAndForeignStampsNeverProduceFewOccasionNotice(t)
            % Failed before the few-occasion notice was added, at its positive control only (a coherent stamp printed no notice); the stamp arms passed.
            pd=dataFixture(true); pd.rel.out.nocc=2;
            lines=psyrat_provenance_lines(pd);
            t.verifyNumElements(lines(contains(lines,'Few occasions')),1,'coherent stamp');
            %The first two reach the 15/16 block and fail the stamp check there,
            %so they guard the placement inside if ~isempty(newlines).
            names={'surface target unknown','analysis 15 label on a 16 stamp', ...
                'analysis ic_dynrel','gammascale 1','stamp removed'};
            cases=repmat({pd},1,numel(names));
            cases{1}.rel.out.gamma_difftrt_target.surface_target='unknown';
            cases{2}.rel.analysis='ic_diff_dynrel_trt';
            cases{3}.rel.analysis='ic_dynrel';
            cases{4}.rel.gammascale=1;
            cases{5}.rel.out=rmfield(cases{5}.rel.out,'gamma_difftrt_target');
            for k=1:numel(cases)
                lines=psyrat_provenance_lines(cases{k});
                t.verifyFalse(any(contains(lines,'Few occasions')),names{k});
            end
        end
        function testFewOccasionNoticeIsSafeWithAnUnreadableCount(t)
            % Failed before the few-occasion notice was added, at its positive control only; every unreadable-count arm passed.
            pd=dataFixture(true); pd.rel.out.nocc=2;
            lines=psyrat_provenance_lines(pd);
            t.verifyNumElements(lines(contains(lines,'Few occasions')),1,'readable count of 2');
            %char(2) has the code 2, and [2 NaN] has one readable entry below
            %five: validation is all-or-nothing, so neither may print.
            %Since G160 (2026-11-19) these headers carry a separate disclosure,
            %'Few-occasion check (...): unavailable', which does not contain
            %'Few occasions', so this test still holds as written; that line is
            %tested in TestGammaDifftrtFewOccasionNotices and ...Artifacts.
            names={'missing'}; cases={pd}; cases{1}.rel.out=rmfield(cases{1}.rel.out,'nocc');
            bad={'empty',[]; 'char',char(2); 'NaN',NaN; 'Inf',Inf; 'non-integer',2.5; ...
                'zero',0; 'negative',-1; 'complex',complex(2,1); 'logical',true; 'cell',{2}; ...
                'struct',struct('a',1); 'matrix',[2 4;3 5]; 'one unreadable entry',[2 NaN]};
            for k=1:size(bad,1)
                names{end+1}=bad{k,1}; cases{end+1}=pd; cases{end}.rel.out.nocc=bad{k,2}; %#ok<AGROW>
            end
            for k=1:numel(cases)
                try
                    lines=psyrat_provenance_lines(cases{k});
                catch err
                    t.verifyFail(sprintf('%s: provenance raised %s',names{k},err.identifier));
                    continue;
                end
                t.verifyFalse(any(contains(lines,'Few occasions')),names{k});
                t.verifyTrue(any(startsWith(lines,'Gamma dynamic two-facet difference:')),names{k});
            end
        end
        function testFewOccasionNoticeSitsBetweenOccasionPriorAndCenters(t)
            % Failed before the few-occasion notice was added: there was no 'Few occasions' line to place.
            pd=dataFixture(true); pd.rel.priors=psyrat_default_priors();
            pd.rel.out.mu_prior_center=[2.079442;1.791759];
            pd.rel.out.log_sigma_prior_center=[0.9808298;0.6931472];
            lines=psyrat_provenance_lines(pd);
            iocc=find(startsWith(lines,'Occasion SD prior'));
            ifew=find(startsWith(lines,'Few occasions'));
            icen=find(startsWith(lines,'Intercept prior centers'));
            t.verifyNumElements(iocc,1); t.verifyNumElements(ifew,1); t.verifyNumElements(icen,1);
            if isscalar(iocc) && isscalar(ifew) && isscalar(icen)
                t.verifyLessThan(iocc,ifew); t.verifyLessThan(ifew,icen);
            end
        end
        function testFewOccasionNoticeReachesReportOnceAndNotTheEstimandNote(t)
            % Failed before the few-occasion notice was added: report.provenance and the written headers carried no 'Few occasions' line (the five-level arms passed).
            for subject=[false true]
                pd=dataFixture(subject); what=pd.rel.analysis; %fixture count: 4 levels
                folder=tempname; mkdir(folder); t.addTeardown(@()rmdir(folder,'s'));
                report=psyrat_report(pd,'ngrid',3,'outdir',folder,'format','.csv');
                hit=report.provenance(contains(report.provenance,'Few occasions'));
                t.verifyNumElements(hit,1,what);
                if isscalar(hit)
                    t.verifySubstring(hit{1},'4 occasion level(s)',what);
                end
                t.verifyFalse(contains(report.estimand_note,'Few occasions'),what);
                t.assertNotEmpty(report.files,what);
                for k=1:numel(report.files)
                    t.verifyEqual(numel(strfind(fileread(report.files{k}),'Few occasions')),1,report.files{k});
                end
                pd.rel.out.nocc=5;
                five=psyrat_report(pd,'ngrid',3);
                t.verifyFalse(any(contains(five.provenance,'Few occasions')),what);
            end
        end
        function testFewOccasionNoticeReachesViewerExportHeaders(t)
            % Failed before the few-occasion notice was added: neither viewer CSV header carried a 'Few occasions' line.
            d=G107ExportFixtures.installShadows();
            t.addTeardown(@()G107ExportFixtures.removeShadows(d));
            folder=tempname; mkdir(folder); t.addTeardown(@()rmdir(folder,'s'));
            pd=dataFixture(true); %analysis 16, fixture count: 4 levels
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig=findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            labels={'Save variance table (CSV)','Save per-participant table (CSV)'};
            for k=1:numel(labels)
                outfile=fullfile(folder,sprintf('export%d.csv',k));
                G107ExportFixtures.resetDialogs({outfile},'decline');
                b=findall(fig,'Style','pushbutton','String',labels{k});
                t.assertNumElements(b,1,labels{k});
                b.Callback(b,[]);
                st=G107ExportFixtures.dialogState();
                t.verifyEmpty(st.questdlgCalls,labels{k});
                t.assertTrue(isfile(outfile),labels{k});
                body=fileread(outfile);
                t.verifyEqual(numel(strfind(body,'Few occasions')),1,labels{k});
                t.verifySubstring(body,'4 occasion level(s)',labels{k});
            end
        end
        function testFewOccasionNoticeLeavesTheCaptionBuilderUnchanged(t)
            % Passed before the notice was added (a guard): the caption builder never reads the occasion count.
            for subject=[false true]
                pd2=dataFixture(subject); pd2.rel.out.nocc=2;
                pd5=dataFixture(subject); pd5.rel.out.nocc=5;
                for perpart=[false true]
                    L2=psyrat_gamma_difftrt_lines(pd2.rel.out,perpart);
                    t.verifyEqual(L2,psyrat_gamma_difftrt_lines(pd5.rel.out,perpart));
                    t.verifyFalse(any(contains(L2,'Few occasions')));
                    t.assertGreaterThanOrEqual(numel(L2),2);
                    t.verifyTrue(startsWith(L2{2},'Surface:'));
                end
            end
        end
        function testFewOccasionNoticeIsAbsentForOtherDesigns(t)
            % Passed before the notice was added (a guard): only Gamma analyses 15/16 reach the notice.
            %This exercises the outer gate (family and exact analysis label) only.
            %Each case is this class's 15/16 fixture with the family or the label
            %changed and the 15/16 stamp left in place, with a count of 2; it is
            %not a realistic result of analysis 20 or of a Gaussian 15/16 fit.
            names={'Gamma analysis 20','Gaussian analysis 15','Gaussian analysis 16'};
            cases={dataFixture(true),dataFixture(false),dataFixture(true)};
            cases{1}.rel.analysis='ic_diff_dynrel_sserrvar_trt_rescor';
            cases{2}.rel.family='gaussian';
            cases{3}.rel.family='gaussian';
            for k=1:numel(cases)
                cases{k}.rel.out.nocc=2;
                lines=psyrat_provenance_lines(cases{k});
                t.verifyFalse(any(contains(lines,'Few occasions')),names{k});
            end
        end
        function testViewerFewOccasionLineFollowsTheFittedCount(t)
            % Failed before the viewer line was added (G160, 15/16 portion): no control had the Tag psyrat_dynrel_fewocc_note.
            % A headless check of the control's text and box only; how it
            % wraps and reads on screen needs the click-through.
            tag='psyrat_dynrel_fewocc_note';
            for subject=[false true]
                for n=[2 4 5]
                    pd=dataFixture(subject); pd.rel.out.nocc=n;
                    what=sprintf('%s, %d occasion levels',pd.rel.analysis,n);
                    fig=viewer(t,pd);
                    note=findobj(fig,'Tag',tag);
                    if n<5
                        t.assertNumElements(note,1,what);
                        t.verifyEqual(char(note.String),PsyRATGammaDifftrtFewOccFixture.viewerLine( ...
                            sprintf('Few occasions: %d fitted occasion level(s), fewer than five.',n)),what);
                        %a single-stratum result names no stratum
                        t.verifyFalse(contains(note.String,'stratum'),what);
                        %the fitted count is told apart from the D-study setting
                        t.verifySubstring(note.String,'sets the D-study projection; it does not change this fitted count',what);
                        verifyFewOccLayout(t,fig,what);
                    else
                        t.verifyEmpty(note,what);
                    end
                    %the existing short caution is still there, unchanged
                    caution=findobj(fig,'Tag','psyrat_dynrel_restriction_note');
                    t.assertNumElements(caution,1,what);
                    t.verifySubstring(char(caution.String),'Gamma dynamic two-facet difference.',what);
                    close(fig,'force');
                end
            end
        end
        function testViewerFewOccasionLineNamesOnlyStrataBelowFive(t)
            % Failed before the viewer line was added (G160, 15/16 portion): no control had the Tag psyrat_dynrel_fewocc_note.
            for subject=[false true]
                pd=PsyRATGammaDifftrtFewOccFixture.withCase(subject,'two'); %G1: 5, G2: 2
                fig=viewer(t,pd); what=[pd.rel.analysis ', counts 5 and 2'];
                note=findobj(fig,'Tag','psyrat_dynrel_fewocc_note');
                t.assertNumElements(note,1,what);
                t.verifyEqual(char(note.String),PsyRATGammaDifftrtFewOccFixture.viewerLine( ...
                    'Few occasions: fewer than five fitted occasion levels in stratum G2 (2).'),what);
                t.verifyFalse(contains(note.String,'G1'),what);
                verifyFewOccLayout(t,fig,what);
                close(fig,'force');
                pd.rel.out.nocc=[3 4];
                fig=viewer(t,pd); what=[pd.rel.analysis ', counts 3 and 4'];
                note=findobj(fig,'Tag','psyrat_dynrel_fewocc_note');
                t.assertNumElements(note,1,what);
                t.verifySubstring(char(note.String),'in stratum G1 (3) and stratum G2 (4).',what);
                close(fig,'force');
            end
        end
        function testViewerDisclosesAnUnavailableCount(t)
            % Failed before the viewer line was added (G160, 15/16 portion): nothing on screen said the count was unavailable.
            V=PsyRATGammaDifftrtFewOccFixture.viewerUnavailable();
            for subject=[false true]
                names={'legacy result with no count','malformed count [2 NaN]','count with letters', ...
                    'scalar count, two strata'};
                cases={dataFixture(subject),dataFixture(subject),dataFixture(subject), ...
                    PsyRATGammaDifftrtFewOccFixture.withCase(subject,'two')};
                cases{1}.rel.out=rmfield(cases{1}.rel.out,'nocc');
                cases{2}.rel.out.nocc=[2 NaN];
                cases{3}.rel.out.nocc='2';
                cases{4}.rel.out.nocc=2;
                for k=1:numel(cases)
                    what=sprintf('%s, %s',cases{k}.rel.analysis,names{k});
                    fig=viewer(t,cases{k});
                    note=findobj(fig,'Tag','psyrat_dynrel_fewocc_note');
                    t.assertNumElements(note,1,what);
                    t.verifyEqual(char(note.String),V,what);
                    t.verifyFalse(contains(note.String,'Few occasions:'),what);
                    verifyFewOccLayout(t,fig,what);
                    close(fig,'force');
                end
            end
        end
        function testViewerFewOccasionLineIsAbsentForOtherDesigns(t)
            % Passed before the viewer line was added (a guard): only Gamma 15/16 results get the line.
            %Each case has a fitted count of 2. The relabeled ones reuse the
            %15/16 fixture (the viewer builds no summary when it opens).
            names={'Gamma 15/16 fixture with gammascale 1','Gaussian analysis 15', ...
                'Gaussian analysis 16','Gaussian analysis 14 (factory)'};
            cases={dataFixture(false),dataFixture(false),dataFixture(true), ...
                PsyRATTestDataFactory.makeDynrelTrtSummaryData()};
            cases{1}.rel.gammascale=1;
            cases{2}.rel.family='gaussian'; cases{3}.rel.family='gaussian';
            cases{4}.rel.out.nocc=2;
            for k=1:numel(cases)
                cases{k}.rel.out.nocc=2;
                fig=viewer(t,cases{k});
                t.verifyEmpty(findobj(fig,'Tag','psyrat_dynrel_fewocc_note'),names{k});
                close(fig,'force');
            end
        end
    end
end
function fig=viewer(t,pd)
name='Dynamic Reliability: View Results';
close(findall(0,'Type','figure','Name',name),'force');
t.addTeardown(@()close(findall(0,'Type','figure','Name',name),'force'));
psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
fig=findall(0,'Type','figure','Name',name);
t.assertNumElements(fig,1);
end
function verifyFewOccLayout(t,fig,what)
%The few-occasion box lies inside the window, under the short caution and
%above the Coefficient row, and overlaps no other control. Geometry only:
%whether its text fits the box is for the click-through.
note=findobj(fig,'Tag','psyrat_dynrel_fewocc_note');
caution=findobj(fig,'Tag','psyrat_dynrel_restriction_note');
t.assertNumElements(note,1,what); t.assertNumElements(caution,1,what);
p=note.Position; f=fig.Position;
t.verifyGreaterThanOrEqual(p(1),0,what); t.verifyGreaterThanOrEqual(p(2),0,what);
t.verifyLessThanOrEqual(p(1)+p(3),f(3),what); t.verifyLessThanOrEqual(p(2)+p(4),f(4),what);
t.verifyLessThanOrEqual(p(2)+p(4),caution.Position(2),[what ': under the caution']);
%the window grows down, so it still fits a 1728x1117 display (the invariant
%TestGammaDynrelSurfaceTarget pins for the gamma two-facet viewers)
t.verifyGreaterThanOrEqual(f(2),0,[what ': window bottom']);
t.verifyLessThanOrEqual(f(2)+f(4),1117,[what ': window top']);
t.verifyEqual(note.Tooltip,note.String,[what ': the tooltip repeats the text']);
others=findall(fig,'Type','uicontrol');
others=others(others~=note);
for h=others(:)'
    q=h.Position;
    overlapw=min(p(1)+p(3),q(1)+q(3))-max(p(1),q(1));
    overlaph=min(p(2)+p(4),q(2)+q(4))-max(p(2),q(2));
    s=h.String; if iscell(s); s=strjoin(s,' '); end
    t.verifyFalse(overlapw>0 && overlaph>0,sprintf('%s: the few-occasion box overlaps %s "%s"', ...
        what,h.Style,char(s)));
end
end
function out=fire(t,fig,label)
before=findall(0,'Type','figure','Tag','psyrat_output');
buttons=findall(fig,'Style','pushbutton'); found=false;
for b=buttons(:)'
    value=b.String; if iscell(value); value=strjoin(value,' '); end
    if contains(string(value),label)
        callback=b.Callback; callback(b,[]); found=true; break;
    end
end
t.assertTrue(found);
after=findall(0,'Type','figure','Tag','psyrat_output');
out=setdiff(after,before); t.assertNumElements(out,1);
end
function pd=dataFixture(subject)
r=fixture(subject); r.filename='gamma_dynamic_twofacet_presentation.psyrat';
[~,r.out.gamma_difftrt_target]=psyrat_gamma_difftrt_target(r);
pd=struct('rel',r,'ver','test','proc',struct('savename',r.filename));
end
function r = fixture(subject)
n = 5; rep = @(x) repmat(x,n,1);
r = struct('analysis','ic_diff_dynrel_trt','family','gamma','gammascale',2,...
    'ndim',1,'dim_names',{{'dim1'}});
if subject; r.analysis = 'ic_diff_dynrel_sserrvar_trt'; end
values = struct('b',rep([1.2 1.0]),'b_sigma',rep([-.3 -.1]),...
    'b_dim',rep([.1 -.05]),'b_sigma_dim',rep([.08 -.02]),...
    'sd_id',rep([.25 .3 .35 .4]),'sd_trl',rep([.1 .12]),...
    'sd_occ',rep([.15 .18]),'sd_tid',rep([.08 .07]),...
    'sd_oid',rep([.09 .1]),'sd_to',rep([.05 .06]),...
    'cor_t',rep(.3),'cor_o',rep(.2),'cor_pt',rep(.15),...
    'cor_po',rep(-.1),'cor_ot',rep(.25));
values.cor_id = repmat(reshape(eye(4),1,4,4),n,1,1);
values.cor_id(:,1,2) = .4; values.cor_id(:,2,1) = .4;
r.out = struct();
f = fieldnames(values);
for k = 1:numel(f); r.out.(f{k}) = {num2cell(values.(f{k}))}; end
r.out.labels = {'none'}; r.out.dimz = {[-1;0;1]};
r.out.ntrials = 5; r.out.ntrials_ev = [3;7]; r.out.nocc = 4;
r.out.elabels = {'A';'B'}; r.out.glabels = {'none'};
r.out.er_var_ss1 = {num2cell(rep([-.4 -.3 -.2]))};
r.out.er_var_ss2 = {num2cell(rep([-.2 -.1 0]))};
r.out.ssinfo = {table((1:3)',[2;3;1],[-1;0;1],[3;4;5],[7;8;9],[5;6;7],...
    4*ones(3,1),4*ones(3,1),'VariableNames',...
    {'id','id2','z1','trls1','trls2','trls','occs1','occs2'})};
end
