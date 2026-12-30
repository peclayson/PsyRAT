classdef TestGammaDynamicTwoFacetCancellation < PsyRATTestBase
    % Independent numerical tests for the new Gamma15/16 contrast arithmetic.
    % Expected values enumerate all63 support unions at90/120 decimal digits,
    % starting from the EXACT binary64 inputs pinned in the fixture. No Stan,
    % sampling, production converter, or proposed repair computes expectations.
    % Five identical draws make every displayed mean/interval endpoint equal
    % to the independently computed draw target; this is not MCMC validation.
    % Predeclared tolerance:1e-11 relative plus32 ULP at the expected value's
    % scale (realmin floor). Large event variance cannot excuse a lost contrast.

    properties (TestParameter)
        CaseName = {'shared_boundary','shared_interior','shared_balanced', ...
            'shared_unequal','near_equal_parameters','unequal_signed', ...
            'negative_correlations','independent_events','zero_nonperson', ...
            'zero_person','zero_mean_sds','tiny_mean_sds','fractional_effective_counts', ...
            'one_event_zero_sd','large_log_sd'};
    end

    methods (Test)
        function testFixturePinsExactBinary64Inputs(t)
            bundle=localBundle();
            t.verifyEqual(bundle.tolerance.relative,1e-11);
            t.verifyEqual(bundle.tolerance.ulp_multiple,32);
            t.verifyLessThan(str2double(bundle.oracle.max_relative_precision_difference),1e-60);
            t.verifyEqual(numel(bundle.cases),15);
            for k=1:numel(bundle.cases)
                c=bundle.cases(k);x=c.inputs;
                actual=[x.alpha(:);x.log_sigma(:);x.scale_sd(:);x.mean_sd(:); ...
                    x.rho(:);x.own_log_sigma(:);x.counts(:);x.nocc];
                t.verifyEqual(actual,c.input_vector_column_major(:),'AbsTol',0,c.name);
                t.verifyEqual(lower(num2hex(actual)),char(string(c.input_binary64_hex)),c.name);
                t.verifyEqual(actual,str2double(string(c.input_exact_decimal)),'AbsTol',0,c.name);
            end
        end

        function testPublicSurfacesAndSubjectCoefficients(t,CaseName)
            c=localCase(CaseName);group=localCarrier(c,false);person=localCarrier(c,true);
            for kind=1:3
                previous=[];
                for target={'population_marginal','typical_person'}
                    ref=c.expected.targets.(target{1});want=ref.surface_allocations(kind);
                    args={'ngrid',3,'nocc',c.inputs.nocc,'reltype',kind,'surface_target',target{1}};
                    g=psyrat_dynrel_summary(group,args{:});s=psyrat_dynrel_summary(person,args{:});
                    prefix=sprintf('%s/%s/kind%d',CaseName,target{1},kind);
                    for summary={g,s}
                        out=summary{1}.strata;
                        for name={'G','D','ICCg','ICCd'}
                            for stat={'pt','ll','ul'}
                                localNear(t,out.(name{1}).(stat{1}),want.(name{1}), ...
                                    [prefix '/' name{1} '/' stat{1}]);
                            end
                        end
                        localNear(t,out.sige_pt,ref.surface_sd,[prefix '/surface residual SD']);
                    end
                    own=c.expected.targets.own_person.allocations(kind);
                    fields={'gen','G';'dep','D';'iccg','ICCg';'iccd','ICCd'; ...
                        'sem_gen','sem_gen';'sem_dep','sem_dep'};
                    T=s.strata.ssrel_table;
                    for k=1:size(fields,1)
                        for stat={'pt','ll','ul'}
                            localNear(t,T.([fields{k,1} '_' stat{1}]),own.(fields{k,2}), ...
                                [prefix '/subject/' fields{k,1} '/' stat{1}]);
                        end
                    end
                    if ~isempty(previous)
                        t.verifyEqual(T,previous,'Changing the reference Q target changed own-person results.');
                    end
                    previous=T;
                end
            end
        end

        function testVarianceTableContrastsAndObservationRows(t,CaseName)
            c=localCase(CaseName);r=localCarrier(c,false);names={'p','o','i','po','pt','io'};
            mean=localNumbers(c.expected.mean);v1=localNumbers(c.expected.event1);
            v2=localNumbers(c.expected.event2);cov=localNumbers(c.expected.covariance);
            for target={'population_marginal','typical_person'}
                s=psyrat_dynrel_summary(r,'ngrid',3,'surface_target',target{1});T=s.strata.varcomp;
                prefix=[CaseName '/' target{1} '/table'];ref=c.expected.targets.(target{1});
                for k=1:6
                    localTable(t,T,sprintf('sigma^2_%s_delta(0)',names{k}),mean(k),prefix);
                    localTable(t,T,sprintf('sigma^2_%s,1(0)',names{k}),v1(k),prefix);
                    localTable(t,T,sprintf('sigma^2_%s,2(0)',names{k}),v2(k),prefix);
                    localTable(t,T,sprintf('sigma_%s,12(0)',names{k}),cov(k),prefix);
                end
                Q=localNumbers(ref.Q);pooled=localNumbers(ref.pooled_event);raw=localNumbers(ref.raw);
                localTable(t,T,'R_1(0)',v1(7),prefix);localTable(t,T,'R_2(0)',v2(7),prefix);
                for event=1:2
                    localTable(t,T,sprintf('Q_%d(0)',event),Q(event),prefix);
                    localTable(t,T,sprintf('sigma^2_pto,e,%d(0)',event),pooled(event),prefix);
                end
                localTable(t,T,'sigma_pto,12(0)',cov(7),prefix);
                localTable(t,T,'sigma^2_pto,e_delta(0)',raw(7),prefix);
                label=char(T.component(strcmp(T.symbol,'sigma^2_pto,e_delta(0)')));
                t.verifyTrue(contains(label,'z = 0 (observed score; '),label);
            end
        end

        function testDirectSurfaceWrapperKeepsFractionalCounts(t)
            c=localCase('fractional_effective_counts');args=localRawArgs(c);
            for kind=1:3
                for target={'population_marginal','typical_person'}
                    ref=c.expected.targets.(target{1});want=ref.allocations(kind);
                    out=psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                        'obs',c.inputs.counts(:)','nocc',c.inputs.nocc,'z1',0, ...
                        'reltype',kind,'surface_target',target{1});
                    prefix=sprintf('fractional direct wrapper/%s/kind%d',target{1},kind);
                    for field={'G','D','ICCg','ICCd'}
                        for stat={'pt','ll','ul'}
                            localNear(t,out.(field{1}).(stat{1}),want.(field{1}), ...
                                [prefix '/' field{1} '/' stat{1}]);
                        end
                    end
                    localNear(t,out.sige_pt,ref.surface_sd,[prefix '/residualSD']);
                end
            end
        end

        function testFullWidthIntervalsKeepEndpointSemantics(t)
            first=localCase('shared_boundary');second=localCase('shared_interior');
            args=localRawArgs(first);args(end-1:end)=[]; %remove default CI
            for k=1:2:numel(args)
                if strcmp(args{k},'ndim'),continue;end
                args{k+1}=repmat(args{k+1},2,1,1);
                if strcmp(args{k},'cor_id')
                    args{k+1}(2,1,2)=second.inputs.rho(1);
                    args{k+1}(2,2,1)=second.inputs.rho(1);
                elseif startsWith(args{k},'cor_')
                    args{k+1}(2)=second.inputs.rho(1);
                end
            end
            for target={'population_marginal','typical_person'}
                a=first.expected.targets.(target{1}).allocations(3);
                b=second.expected.targets.(target{1}).allocations(3);
                out=psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                    'obs',[1 1],'nocc',1,'z1',0,'reltype',3,'surface_target',target{1},'CI',1);
                for field={'G','D','ICCg','ICCd'}
                    draws=[localNumbers(a.(field{1})) localNumbers(b.(field{1}))];
                    localNear(t,[out.(field{1}).pt out.(field{1}).ll out.(field{1}).ul], ...
                        [mean(draws) min(draws) max(draws)],['CI1 surface/' target{1} '/' field{1}]);
                end
            end
            people=table(1,1,0,1,1,1,1,1,'VariableNames', ...
                {'id','id2','z1','trls1','trls2','trls','occs1','occs2'});
            [g,d]=psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:},'idtable',people, ...
                'er_ss1',repmat(first.inputs.own_log_sigma(1),2,1), ...
                'er_ss2',repmat(first.inputs.own_log_sigma(2),2,1),'nocc',1,'reltype',3,'CI',1);
            a=first.expected.targets.own_person.allocations(3);
            b=second.expected.targets.own_person.allocations(3);
            for k=1:2
                rows={g,d};T=rows{k};fields={'G','ICCg','sem_gen';'D','ICCd','sem_dep'};
                output={'rel','icc','sem'};
                for j=1:3
                    draws=[localNumbers(a.(fields{k,j})) localNumbers(b.(fields{k,j}))];
                    localNear(t,[T.([output{j} '_pt']) T.([output{j} '_ll']) T.([output{j} '_ul'])], ...
                        [mean(draws) min(draws) max(draws)],['CI1 subject/' fields{k,j}]);
                end
            end
        end

        function testFiniteComponentsFailLoudlyOnAggregateOverflow(t)
            %Every supplied component is finite; allocated error or U+error
            %can still overflow. Returning coefficient0 would be incorrect.
            values=repmat(realmax('double')/2,1,7);
            parts=struct('raw',values,'projected',values);
            t.verifyError(@()psyrat_gamma_difftrt_metrics(parts,1,.95), ...
                'dynrel:nonfinitecontrast','CE true G=.5; overflowing error sums must not produce0.');
            values=zeros(1,7);values([1 7])=.6*realmax('double');
            parts=struct('raw',values,'projected',values);
            t.verifyError(@()psyrat_gamma_difftrt_metrics(parts,3,.95), ...
                'dynrel:nonfinitecontrast','Finite U and error with overflowing denominator must not produce0.');
        end

        function testContrastHelperAgainstIndependentOracle(t,CaseName)
            c=localCase(CaseName);x=c.inputs;
            for target={'population_marginal','typical_person','own_person'}
                want=c.expected.targets.(target{1});Q=localNumbers(want.Q);
                actual=psyrat_gamma_difftrt_contrast(x.alpha(1),x.mean_sd(:,1)', ...
                    x.alpha(2),x.mean_sd(:,2)',x.rho(:)',Q(1),Q(2),x.counts(:)',x.nocc);
                prefix=[CaseName '/' target{1} '/helper'];
                for field={'mean','event1','event2'}
                    localNear(t,actual.(field{1}),c.expected.(field{1}),[prefix '/' field{1}]);
                end
                for field={'raw','projected','projected_mean'}
                    localNear(t,actual.(field{1}),want.(field{1}),[prefix '/' field{1}]);
                end
            end
        end
    end
end

function bundle=localBundle()
persistent cache
if isempty(cache)
    root=fileparts(mfilename('fullpath'));
    cache=jsondecode(fileread(fullfile(root,'fixtures','gamma_dynamic_twofacet_cancellation.json')));
end
bundle=cache;
end
function c=localCase(name)
b=localBundle();idx=find(strcmp({b.cases.name},name));assert(isscalar(idx));c=b.cases(idx);
end
function x=localNumbers(x)
if ~isnumeric(x),x=str2double(string(x));end
x=double(x);
end
function localNear(t,got,want,label)
want=localNumbers(want);got=double(got);
if isscalar(want),want=repmat(want,size(got));else,want=reshape(want,size(got));end
allow=1e-11*abs(want)+max(32*eps(abs(want)),realmin('double'));
ratio=abs(got-want)./allow;ratio(~isfinite(got)|~isfinite(want))=Inf;
[worst,ix]=max(ratio(:));
t.verifyLessThanOrEqual(worst,1,sprintf('%s: got %.17g, oracle %.17g, allowed %.4g', ...
    label,got(ix),want(ix),allow(ix)));
end
function localTable(t,T,symbol,want,prefix)
row=find(strcmp(T.symbol,symbol));t.assertEqual(numel(row),1,[prefix '/' symbol]);
for field={'estimate','ci_lower','ci_upper'}
    localNear(t,T.(field{1})(row),want,[prefix '/' symbol '/' field{1}]);
end
end
function r=localCarrier(c,subject)
x=c.inputs;n=5;rep=@(v)repmat(v,n,1);
r=struct('analysis','ic_diff_dynrel_trt','family','gamma','gammascale',2,'ndim',1,'dim_names',{{'dim1'}});
if subject,r.analysis='ic_diff_dynrel_sserrvar_trt';end
values=struct('b',rep(x.alpha(:)'),'b_sigma',rep(x.log_sigma(:)'), ...
    'b_dim',rep([0 0]),'b_sigma_dim',rep([0 0]), ...
    'sd_id',rep([x.mean_sd(1,:) x.scale_sd(:)']), ...
    'sd_occ',rep(x.mean_sd(2,:)),'sd_trl',rep(x.mean_sd(3,:)), ...
    'sd_oid',rep(x.mean_sd(4,:)),'sd_tid',rep(x.mean_sd(5,:)),'sd_to',rep(x.mean_sd(6,:)), ...
    'cor_o',rep(x.rho(2)),'cor_t',rep(x.rho(3)),'cor_po',rep(x.rho(4)), ...
    'cor_pt',rep(x.rho(5)),'cor_ot',rep(x.rho(6)));
values.cor_id=repmat(reshape(eye(4),1,4,4),n,1,1);
values.cor_id(:,1,2)=x.rho(1);values.cor_id(:,2,1)=x.rho(1);
r.out=struct();fields=fieldnames(values);
for k=1:numel(fields),r.out.(fields{k})={num2cell(values.(fields{k}))};end
r.out.labels={'none'};r.out.dimz={[-1;0;1]};r.out.ntrials=mean(x.counts);
r.out.ntrials_ev=x.counts(:);r.out.nocc=x.nocc;r.out.elabels={'A';'B'};r.out.glabels={'none'};
r.out.er_var_ss1={num2cell(rep(x.own_log_sigma(1)))};
r.out.er_var_ss2={num2cell(rep(x.own_log_sigma(2)))};
r.out.ssinfo={table(1,1,0,x.counts(1),x.counts(2),mean(x.counts),x.nocc,x.nocc, ...
    'VariableNames',{'id','id2','z1','trls1','trls2','trls','occs1','occs2'})};
end

function args=localRawArgs(c)
x=c.inputs;cor=reshape(eye(4),1,4,4);cor(1,1,2)=x.rho(1);cor(1,2,1)=x.rho(1);
args={'b',x.alpha(:)','b_sigma',x.log_sigma(:)','b_dim',[0 0],'b_sigma_dim',[0 0], ...
    'sd_id',[x.mean_sd(1,:) x.scale_sd(:)'],'sd_occ',x.mean_sd(2,:),'sd_trl',x.mean_sd(3,:), ...
    'sd_oid',x.mean_sd(4,:),'sd_tid',x.mean_sd(5,:),'sd_to',x.mean_sd(6,:), ...
    'cor_id',cor,'cor_o',x.rho(2),'cor_t',x.rho(3),'cor_po',x.rho(4), ...
    'cor_pt',x.rho(5),'cor_ot',x.rho(6),'ndim',1,'CI',.95};
end
