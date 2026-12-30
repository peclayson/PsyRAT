classdef TestFitlmeCoefficientPoint < matlab.unittest.TestCase
    methods (Test)
        function policyUsesOnlyTheRecordedOriginalStratum(t)
            original = struct('sig_u',1,'sig_trl',.5,'sig_e',2);
            fit = struct('original',struct('valid',true),'point',original,'label','A');
            rel = struct('engine','fitlme','out',struct('labels',{{'A'}}),...
                'engine_meta',struct('fits',fit));
            t.verifyEmpty(psyrat_fitlme_point(rel,1));
            rel.engine_meta.coefficient_point_estimator = 'original_reml';
            t.verifyEqual(psyrat_fitlme_point(rel,1),original);
            rel.engine = 'cmdstan';
            t.verifyEmpty(psyrat_fitlme_point(rel,1));
            rel.engine = 'fitlme';
            rel.engine_meta.fits.label = 'B';
            t.verifyError(@()psyrat_fitlme_point(rel,1),'PsyRAT:coefficientPointFit');
            rel.engine_meta.fits.label = 'A';
            rel.engine_meta.fits.original.valid = false;
            t.verifyEmpty(psyrat_fitlme_point(rel,1));
        end

        function bothCoefficientsKeepOriginalBootstrapEndpoints(t)
            stratum.original_reml_point = struct('sig_u',0,'sig_trl',.5,'sig_e',2);
            for gc = 1:2
                args = {'gcoeff',gc,'metric','global','bp',[2;3;4],...
                    'wp',[2;2;2],'i',[1;1;1],'obs',[2 5],'CI',.9};
                [lo,meanpoint,hi] = psyrat_rel_sing(args{:});
                [newlo,pt,newhi] = psyrat_rel_with_point(@psyrat_rel_sing,stratum,args{:});
                t.verifyEqual(newlo,lo);
                t.verifyEqual(newhi,hi);
                t.verifyEqual(pt,zeros(1,4));
                t.verifyGreaterThan(meanpoint,pt);
                t.verifyLessThan(pt,lo);
            end
        end

        function crossedOriginalPointUsesRequestedOccasionsAndTrials(t)
            p = struct('sig_id',1.2,'sig_occ',.8,'sig_trl',.7,'sig_trlxid',.6,...
                'sig_occxid',.5,'sig_trlxocc',.4,'sig_err',1.7);
            for r=1:3
                for gc=1:2
                    args={'gcoeff',gc,'reltype',r,'obs',[4 8],'nocc',2,'CI',.9,...
                        'bp',p.sig_id,'bo',p.sig_occ,'bt',p.sig_trl,'txp',p.sig_trlxid,...
                        'oxp',p.sig_occxid,'txo',p.sig_trlxocc,'err',p.sig_err};
                    [~,expected] = psyrat_rel_trt(args{:});
                    boot = args;
                    for k = 12:2:numel(boot)
                        boot{k} = [boot{k};boot{k}*1.1];
                    end
                    boot{12}(1)=2;
                    [lo,meanpoint,hi] = psyrat_rel_trt(boot{:});
                    [newlo,pt,newhi] = psyrat_rel_with_point(@psyrat_rel_trt,...
                        struct('original_reml_point',p),boot{:});
                    t.verifyEqual(newlo,lo);
                    t.verifyEqual(newhi,hi);
                    t.verifyEqual(pt,expected);
                    t.verifyNotEqual(pt,meanpoint);
                end
            end
        end

        function outlyingPointAndBothEndpointsRemainVisible(t)
            pd.rel=struct('groups','none','events','none','analysis','ic');
            pd.relsummary.group.event.icc=struct('m',.92,'ll',.1,'ul',.6);
            h=psyrat_ptintervalplot('psyrat_data',pd,'stat','ICC');
            f=ancestor(h(1),'figure'); t.addTeardown(@close,f);
            t.verifyEqual(h.YData,.92);
            bounds=findobj(h.Parent,'Type','errorbar','-and','HandleVisibility','off');
            if isempty(bounds); bounds=findall(h.Parent,'Type','errorbar'); end
            t.verifyEqual(bounds.YData-bounds.YNegativeDelta,.1,'AbsTol',eps);
            t.verifyEqual(bounds.YData+bounds.YPositiveDelta,.6,'AbsTol',eps);
            t.verifyGreaterThan(h.Parent.YLim(2),.92);
        end

        function recalculationWindowShowsTheOriginalFitInEveryLayout(t)
            % The window "Estimate New Reliability Coefficient" rebuilds its data from the stored
            % draws. It must show the original fit, as the main table does, with the interval of
            % the draws. Each of its four layouts (no facet, groups, events, both) has its own
            % copy of that code, and every stratum here has its own values. Where there are
            % several strata, the original fit of the first one failed the validity check, and
            % its row keeps the bootstrap mean.
            t.addTeardown(@() close(findall(groot,'Type','figure')));
            p = struct('sig_id',1.2,'sig_occ',.8,'sig_trl',.7,'sig_trlxid',.6,...
                'sig_occxid',.5,'sig_trlxocc',.4,'sig_err',1.7);
            names = fieldnames(p);
            g = {'g1';'g2'}; e = {'e1';'e2'};
            layouts = {'none','none',{'none'}; g,'none',g; 'none',e,e; ...
                g,e,{'g1_;_e1';'g1_;_e2';'g2_;_e1';'g2_;_e2'}};
            for k = 1:size(layouts,1)
                close(findall(groot,'Type','figure'));
                pd = PsyRATTestDataFactory.makeTRTSummaryData();
                pd.relsummary.reltype_name = 'trt'; pd.relsummary.reltype = 3;
                pd.proc.measheader = 'meas';
                pd.rel = struct('groups',{layouts{k,1}},'events',{layouts{k,2}},'analysis','trt',...
                    'filename','fixture.psyrat','engine','fitlme');
                pd.rel.out.labels = layouts{k,3};
                pd.rel.engine_meta.coefficient_point_estimator = 'original_reml';
                n = numel(layouts{k,3}); expected = cell(n,1);
                pd.rel.out.mu = zeros(3,n);
                for s = 1:n
                    point = p; point.sig_id = p.sig_id*(1+.2*s);
                    failed = n > 1 && s == 1;
                    pd.rel.engine_meta.fits(s) = struct('label',layouts{k,3}{s},...
                        'original',struct('valid',~failed),'point',point);
                    for f = names'
                        pd.rel.out.(f{1})(:,s) = point.(f{1})*[.5;.8;1.1];
                    end
                    pd.rel.out.sig_id(:,s) = point.sig_id*[.2;.4;.6];
                    draws = {'gcoeff',1,'reltype',3,'obs',6,'nocc',1,'CI',.95,...
                        'bp',pd.rel.out.sig_id(:,s),'bo',pd.rel.out.sig_occ(:,s),...
                        'bt',pd.rel.out.sig_trl(:,s),'txp',pd.rel.out.sig_trlxid(:,s),...
                        'oxp',pd.rel.out.sig_occxid(:,s),'txo',pd.rel.out.sig_trlxocc(:,s),...
                        'err',pd.rel.out.sig_err(:,s)};
                    [lo,average,hi] = psyrat_rel_trt(draws{:});
                    fit = draws;
                    fit(12:2:24) = {point.sig_id,point.sig_occ,point.sig_trl,point.sig_trlxid,...
                        point.sig_occxid,point.sig_trlxocc,point.sig_err};
                    [~,original] = psyrat_rel_trt(fit{:});
                    t.assertGreaterThan(abs(original-average),.1,'Premise: the two estimates differ.');
                    if failed, original = average; end
                    expected{s} = sprintf(' %0.2f CI [%0.2f %0.2f]',original,lo,hi);
                end
                ng = numel(cellstr(pd.rel.groups)); ne = numel(cellstr(pd.rel.events));
                pd.relsummary.group = repmat(pd.relsummary.group(1),1,ng);
                for i = 1:ng
                    pd.relsummary.group(i).event = repmat(pd.relsummary.group(i).event(1),1,ne);
                end
                psyrat_trt_reloverallt('psyrat_data',pd,'gui',1);
                first = pressEstimate([]);
                set(findall(groot,'Style','edit'),'String','6');
                pressEstimate(first);
                shown = findall(groot,'Type','figure','Name','Dependability Analyses for 6 Trials');
                t.assertNumElements(shown,1);
                grid = findall(shown,'Type','uitable');
                t.verifyEqual(grid.Data(:,2),expected,sprintf('layout %d',k));
            end
        end
    end
end

function button = pressEstimate(exclude)
% Press an "Estimate New Reliability Coefficient" button other than exclude.
buttons = findall(groot,'Style','pushbutton');
label = arrayfun(@(b) strjoin(cellstr(b.String),' '),buttons,'UniformOutput',false);
button = setdiff(buttons(contains(label,'Estimate New')),exclude);
button = button(1);
feval(button.Callback{1},button,[],button.Callback{2:end});
end
