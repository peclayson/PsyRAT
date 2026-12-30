classdef TestGammaDynamicTwoFacetSummary < PsyRATTestBase
    %Routing/target/extraction-contract checks. Independent formula enumeration
    %and live recovery are separate tests, so these do not claim recovery.
    methods (Test)
        function testGroupSummaryHasExplicitTargetAndCounts(t)
            r = fixture(false);
            s = psyrat_dynrel_summary(r,'ngrid',3,'nocc',4);
            t.verifyEqual(s.surface_target,'population_marginal');
            t.verifyEqual(s.strata.obs_ev,[3 7]);
            t.verifyEqual(s.gamma_difftrt_target.count_rule,'nested_shared_trials');
            t.verifyFalse(isfield(s.gamma_difftrt_target,'maturity'));
            t.verifyEmpty(s.gamma_target);
            t.verifyEmpty(s.strata.ssrel_table);
            t.verifyEmpty(s.strata.quaddiag);
            t.verifyEmpty(s.strata.copula_flags);
            t.verifyTrue(all(isfinite(s.strata.G.pt)));
        end
        function testTargetMovesSurfaceButNotSubjectCoefficients(t)
            r = fixture(true);
            a = psyrat_dynrel_summary(r,'ngrid',3,'nocc',4);
            b = psyrat_dynrel_summary(r,'ngrid',3,'nocc',4,'surface_target','typical_person');
            t.verifyGreaterThan(b.strata.G.pt,a.strata.G.pt);
            t.verifyEqual(b.strata.ssrel_table,a.strata.ssrel_table,'AbsTol',0);
            t.verifyEqual(b.surface_target,'typical_person');
        end
        function testResidualAndObservationRowsHaveIndependentTargets(t)
            r=fixture(false); offset=(-.2:.1:.2)';
            r.out.b={num2cell([1.2+offset,1-.5*offset])};
            r.out.b_sigma={num2cell([-.3+.2*offset,-.1-.3*offset])};
            alpha=cell2mat(r.out.b{1}); ell=cell2mat(r.out.b_sigma{1});
            sid=cell2mat(r.out.sd_id{1});
            scales=cat(3,sid(:,1:2),cell2mat(r.out.sd_occ{1}), ...
                cell2mat(r.out.sd_trl{1}),cell2mat(r.out.sd_oid{1}), ...
                cell2mat(r.out.sd_tid{1}),cell2mat(r.out.sd_to{1}));
            for target={'population_marginal','typical_person'}
                s=psyrat_dynrel_summary(r,'ngrid',3,'surface_target',target{1});
                T=s.strata.varcomp;
                for event=1:2
                    R=independentR(alpha(:,event),squeeze(scales(:,event,:)));
                    if strcmp(target{1},'population_marginal')
                        Q=exp(2*ell(:,event)+2*sid(:,event+2).^2);
                        label='population-marginal';
                    else
                        Q=exp(2*ell(:,event)); label='typical-person';
                    end
                    symbols={sprintf('R_%d(0)',event),sprintf('Q_%d(0)',event), ...
                        sprintf('sigma^2_pto,e,%d(0)',event)};
                    expected={R,Q,R+Q};
                    for k=1:3
                        row=strcmp(T.symbol,symbols{k}); t.assertEqual(sum(row),1);
                        t.verifyEqual(T.estimate(row),mean(expected{k}),'AbsTol',2e-13);
                        t.verifyEqual(T.ci_lower(row),quantile(expected{k},.025),'AbsTol',2e-13);
                        t.verifyEqual(T.ci_upper(row),quantile(expected{k},.975),'AbsTol',2e-13);
                    end
                    t.verifySubstring(T.component{strcmp(T.symbol,symbols{2})},label);
                end
            end
        end
        function testStoredTargetAndExplicitOverride(t)
            r = fixture(false);
            [~,r.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(r,'typical_person');
            a = psyrat_dynrel_summary(r,'ngrid',3);
            b = psyrat_dynrel_summary(r,'ngrid',3,'surface_target','population_marginal');
            t.verifyEqual(a.surface_target,'typical_person');
            t.verifyEqual(b.surface_target,'population_marginal');
            r.out.gamma_difftrt_target.count_rule = 'harmonic';
            t.verifyError(@() psyrat_dynrel_summary(r),'dynrel:gammadifftrttarget');
        end
        function testCountOverrideMetadataRoundTripsWithoutReplayingCounts(t)
            r = fixture(false);
            a = psyrat_dynrel_summary(r,'ngrid',3,'obs',[5 9]);
            r.out.gamma_difftrt_target = a.gamma_difftrt_target;
            b = psyrat_dynrel_summary(r,'ngrid',3);
            t.verifyEqual(b.strata.obs_ev,[3 7]);
            t.verifyEqual(b.gamma_difftrt_target.surface_count_source,'default_per_event_median');
            c = psyrat_dynrel_summary(r,'ngrid',3,'obs',[6 10]);
            t.verifyEqual(c.strata.obs_ev,[6 10]);
            t.verifyEqual(c.gamma_difftrt_target.surface_count_source,'user_override');
        end
        function testMissingOrInvalidEventCountsFail(t)
            r = fixture(false); r.out = rmfield(r.out,'ntrials_ev');
            t.verifyError(@() psyrat_dynrel_summary(r),'dynrel:missingPerEventCounts');
            a = psyrat_dynrel_summary(r,'obs',[4 9],'ngrid',3);
            t.verifyEqual(a.strata.obs_ev,[4 9]);
            r.out.ntrials_ev = [3;NaN];
            t.verifyError(@() psyrat_dynrel_summary(r),'dynrel:badPerEventCounts');
        end
        function testInvalidOccasionRequestsNeverBecomeOne(t)
            for subject=[false true]
                r=fixture(subject);
                for value={NaN,Inf,0,-1,[2 3],[2 2],1+1i,'unknown',{'observed'}}
                    t.verifyError(@()psyrat_dynrel_summary(r,'ngrid',3,'nocc',value{1}), ...
                        'dynrel:badOccasionCounts');
                end
                a=psyrat_dynrel_summary(r,'ngrid',3,'nocc',2.6);
                t.verifyEqual(a.strata.nocc,3);
                for value={NaN,Inf,0,-1,2.5,[],{4},[1 2;3 4]}
                    bad=r; bad.out.nocc=value{1};
                    t.verifyError(@()psyrat_dynrel_summary(bad,'ngrid',3,'nocc','observed'), ...
                        'dynrel:badOccasionCounts');
                end
                bad=r; bad.out=rmfield(bad.out,'nocc');
                t.verifyError(@()psyrat_dynrel_summary(bad,'ngrid',3,'nocc','observed'), ...
                    'dynrel:badOccasionCounts');
                good=psyrat_dynrel_summary(r,'ngrid',3,'nocc','observed');
                t.verifyEqual(good.strata.nocc,4);
            end
        end
        function testIgnoredMarginalWarnsWithoutMislabelingActualTarget(t)
            for subject=[false true]
                r=fixture(subject);
                for target={'population_marginal','typical_person'}
                    expected=psyrat_dynrel_summary(r,'ngrid',3,'surface_target',target{1});
                    actual=t.verifyWarning(@()psyrat_dynrel_summary(r,'ngrid',3, ...
                        'marginal',1,'surface_target',target{1}),'dynrel:marginalgamma');
                    [msg,~]=lastwarn;
                    t.verifySubstring(msg,'surface_target');
                    t.verifyFalse(contains(msg,'using the typical-person'));
                    t.verifyEqual(actual.surface_target,target{1});
                    t.verifyEqual(actual.strata.G,expected.strata.G);
                    t.verifyEqual(actual.strata.ssrel_table,expected.strata.ssrel_table);
                end
            end
        end
        function testPersonComponentLabelRemainsCorrectForAllCoefficients(t)
            r=fixture(false); alpha=cell2mat(r.out.b{1}); sid=cell2mat(r.out.sd_id{1});
            total=sid(:,1:2).^2;
            for field={'sd_occ','sd_trl','sd_oid','sd_tid','sd_to'}
                total=total+cell2mat(r.out.(field{1}){1}).^2;
            end
            means=exp(alpha+total/2); corid=cell2mat(r.out.cor_id{1});
            diagonal=means.^2.*expm1(sid(:,1:2).^2);
            covariance=prod(means,2).*expm1(corid(:,1,2).*prod(sid(:,1:2),2));
            expected=mean(sum(diagonal,2)-2*covariance);
            for reltype=1:3
                s=psyrat_dynrel_summary(r,'ngrid',3,'reltype',reltype,'nocc',4);
                T=s.strata.varcomp; row=strcmp(T.symbol,'sigma^2_p_delta(0)');
                t.assertEqual(sum(row),1);
                t.verifyEqual(T.component{row},'Person difference variance at z = 0 (observed score)');
                t.verifyEqual(T.estimate(row),expected,'AbsTol',2e-13);
            end
        end
        function testSubjectOccasionMismatchFails(t)
            r = fixture(true); r.out.ssinfo{1}.occs2(1) = 3;
            t.verifyError(@() psyrat_dynrel_summary(r,'ngrid',3),'varargin:occasions');
        end
        function testDrawMisalignmentFails(t)
            r = fixture(false); r.out.sd_occ = {num2cell([.1 .2])};
            t.verifyError(@() psyrat_dynrel_summary(r,'ngrid',3),'varargin:draws');
        end
        function testExactCountDivisorAndEqualCountIdentity(t)
            [a,b] = psyrat_difftrt_covcount([3 7],[4 4],'nested_shared_trials');
            t.verifyEqual([1/a,1/b],[3/(3*7),1/4],'AbsTol',eps);
            [old,~] = psyrat_difftrt_covcount([3 7],[4 4],'harmonic');
            t.verifyEqual(old,psyrat_harmmean([3 7]),'AbsTol',0);
            [a,b] = psyrat_difftrt_covcount([7 7],[4 4],'nested_shared_trials');
            [c,d] = psyrat_difftrt_covcount([7 7],[4 4],'harmonic');
            t.verifyEqual([a b],[c d],'AbsTol',0);
            t.verifyError(@() psyrat_difftrt_covcount([3 7],[4 3],'nested_shared_trials'),'varargin:nocc');
        end
        function testUnsupportedTargetDoesNotEnterNewDesign(t)
            r = fixture(false);
            t.verifyError(@() psyrat_dynrel_summary(r,'surface_target','unknown'),'dynrel:badsurfacetarget');
            t.verifyError(@() psyrat_dynrel_summary(r,'remainder_scheme','legacy_observation_only_v1'),...
                'dynrel:remainderschemeunsupported');
        end
    end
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

function R=independentR(alpha,sd)
%Independent support-union expansion: factors P,O,T,PO,PT,OT contribute
%to the highest-order component exactly when their subset touches all facets.
support=[1 2 4 3 5 6]; R=zeros(size(alpha));
for subset=1:63
    members=find(bitget(subset,1:6)); union=0;
    for k=members; union=bitor(union,support(k)); end
    if union==7
        R=R+exp(2*alpha+sum(sd.^2,2)).*prod(expm1(sd(:,members).^2),2);
    end
end
end
