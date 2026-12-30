classdef TestGammaDynamicTwoFacetStressReference < PsyRATTestBase
    % Independent fixture checks for sparse/conditioning recovery inputs.
    methods (Test)
        function testExplicitProfilesUseStandardizedProduct(testCase)
            c=localSmall();c.moderatorProfiles=[(1:8)' [3;1;4;2;8;5;7;6]];
            [~,t]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            z=(c.moderatorProfiles-mean(c.moderatorProfiles))./std(c.moderatorProfiles);
            testCase.verifyEqual(t.Xz,[z z(:,1).*z(:,2)],'AbsTol',1e-14);
            testCase.verifyEqual(t.fixedLogMean(:,1), ...
                log(8)+.18*z(:,1)+.07*z(:,2)+.04*z(:,1).*z(:,2),'AbsTol',1e-14);
        end

        function testCollinearityPreservesEffectsAndRecomputesInteraction(testCase)
            c=localSmall();[~,base]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            c.moderatorPerturbation=1e-3;[~,near]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            z2=base.z+1e-3*base.z2;z2=(z2-mean(z2))/std(z2);
            testCase.verifyEqual(near.z2,z2,'AbsTol',1e-14);
            testCase.verifyEqual(near.Xz(:,3),near.z.*near.z2,'AbsTol',1e-14);
            testCase.verifyEqual(near.personEffects,base.personEffects);
            testCase.verifyEqual(near.facetEffects,base.facetEffects);
            c.moderatorPerturbation=0;[~,aliased]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            testCase.verifyLessThan(rank([ones(c.nsub,1) aliased.Xz]),4);
        end

        function testWholeCellSubsetPreservesSavedObservations(testCase)
            c=localSmall();c.nocc=12;[data,truth]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            mask=mod((1:c.nsub)'+(1:c.nocc),3)~=0;
            [subset,t]=PsyRATGammaDynamicTwoFacetRecovery.retainCells(data,truth,mask);
            testCase.verifyEqual(height(subset),c.nsub*8*sum(c.ntrl));
            testCase.verifyEqual(t.design.personOccasions,8*ones(c.nsub,2));
            testCase.verifyEqual(t.design.globalOccasions,12);
            testCase.verifyEqual(t.design.personTrialsPerCell,repmat(c.ntrl,c.nsub,1));
            testCase.verifyEqual(t.personEffects,truth.personEffects);
            testCase.verifyEqual(t.facetEffects,truth.facetEffects);
            for p=1:c.nsub
                for o=1:c.nocc
                    rows=strcmp(data.id,sprintf('P%03d',p))&strcmp(data.time,sprintf('O%02d',o));
                    got=subset(strcmp(subset.id,sprintf('P%03d',p))&strcmp(subset.time,sprintf('O%02d',o)),:);
                    if mask(p,o),testCase.verifyEqual(got,data(rows,:));
                    else,testCase.verifyEmpty(got);end
                end
            end
            c.retainedCells=mask;
            [generated,t2]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            testCase.verifyEqual(generated,subset);
            testCase.verifyEqual(t2.design,t.design);
        end

        function testMalformedCellInputsFail(testCase)
            c=localSmall();[data,t]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.retainCells(data,t,ones(c.nsub,c.nocc)), ...
                'recovery:cellMask');
            mask=true(c.nsub,c.nocc);mask(1,:)=false;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.retainCells(data,t,mask),'recovery:cellMask');
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.designTruth(data(2:end,:),c),'recovery:cellTrials');
            rows=strcmp(data.id,'P001')&strcmp(data.time,'O01')&strcmp(data.event,'E1');
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.designTruth(data(~rows,:),c),'recovery:cellMask');
        end

        function testMalformedModeratorProfilesFail(testCase)
            c=localSmall();c.moderatorProfiles=ones(c.nsub,2);
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.simulate(c),'recovery:moderators');
            c=localSmall();c.moderatorPerturbation=-1;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.simulate(c),'recovery:moderators');
        end

        function testPreparedTruthMismatchFailsBeforeFitting(testCase)
            c=localSmall();[data,t]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);folder=tempname;
            altered=c;altered.b(1)=altered.b(1)+.1;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.runPrepared(altered,data,t,folder), ...
                'recovery:preparedTruth');
            alteredData=data;alteredData.dim1(1)=alteredData.dim1(1)+.1;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.runPrepared(c,alteredData,t,folder), ...
                'recovery:preparedTruth');
            alteredTruth=t;alteredTruth.Xz(:,3)=0;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.runPrepared(c,data,alteredTruth,folder), ...
                'recovery:preparedTruth');
            testCase.verifyFalse(isfolder(folder));
        end

        function testProjectedTargetsRetainPrecisionRules(testCase)
            for label={'projection8_z1+0_z2+0_G_kind1','projection12_P007_D_kind2'}
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label{1}),'bounded_coefficient');
            end
            for label={'projection8_P007_SEM_relative','projection8_P007_SEM_absolute_kind1'}
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label{1}),'positive_scale');
            end
        end

        function testIncompleteProjectionAuditsCountsAndAllSummaries(testCase)
            [rel,raw,truth]=localProjectionFixture();
            [eight,labels]=PsyRATGammaDynamicTwoFacetRecovery.projectionReference(rel,raw,truth,8);
            [twelve,labels12]=PsyRATGammaDynamicTwoFacetRecovery.projectionReference(rel,raw,truth,12,'observed');
            [one,labels1]=PsyRATGammaDynamicTwoFacetRecovery.projectionReference(rel,raw,truth,1,[]);
            testCase.verifySize(eight,[7 156]);testCase.verifySize(twelve,size(eight));
            testCase.verifyEqual(regexprep(labels,'^projection8_',''),regexprep(labels12,'^projection12_',''));
            testCase.verifyEqual(regexprep(labels,'^projection8_',''),regexprep(labels1,'^projection1_',''));
            ix=strcmp(labels,'projection8_z1+0_z2+0_G_kind3');
            testCase.verifyGreaterThan(twelve(:,ix),eight(:,ix));
            testCase.verifyGreaterThan(eight(:,ix),one(:,ix));
            testCase.verifyEqual(numel(unique(labels)),156);
            broken=rel;broken.out.ssinfo{1}.occs1(1)=7;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.projectionReference(broken,raw,truth,8), ...
                'varargin:occasions');
            broken=rel;broken.out.ssinfo{1}.occs1(:)=12;broken.out.ssinfo{1}.occs2(:)=12;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.projectionReference(broken,raw,truth,8), ...
                'recovery:counts');
        end
    end
end

function c=localSmall()
c=PsyRATGammaDynamicTwoFacetRecovery.configuration('replicate',true);
c.nsub=8;c.nocc=2;c.ntrl=[3 2];
end

function [rel,raw,truth]=localProjectionFixture()
c=localSmall();c.nocc=12;c.retainedCells=mod((1:c.nsub)'+(1:c.nocc),3)~=0;
[~,truth]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
n=7;offset=(-3:3)'*.01;rep=@(x)repmat(x,n,1);
raw=struct('b',rep(c.b)+[offset -offset],'b_sigma',rep(c.b_sigma)+[offset offset], ...
    'b_dim',rep(c.b_dim),'b_sigma_dim',rep(c.b_sigma_dim), ...
    'sd_id',rep([c.sd(1,:) c.scaleSD]),'sd_occ',rep(c.sd(2,:)), ...
    'sd_trl',rep(c.sd(3,:)),'sd_oid',rep(c.sd(4,:)), ...
    'sd_tid',rep(c.sd(5,:)),'sd_to',rep(c.sd(6,:)));
raw.cor_id=repmat(reshape(c.cor_id,1,4,4),n,1,1);
names={'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot'};
for k=1:6,raw.(names{k})=rep(c.cor(k));end
raw.r_id=repmat(reshape(truth.personEffects,1,c.nsub,4),n,1,1);
raw.r_id(:,:,3)=raw.r_id(:,:,3)+offset;
rel=struct('analysis','ic_diff_dynrel_sserrvar_trt','family','gamma','gammascale',2, ...
    'ndim',2,'dim_names',{{'dim1','dim2'}});rel.out=struct();
for f=fieldnames(raw)',rel.out.(f{1})={num2cell(raw.(f{1}))};end
rel.out.labels={'none'};rel.out.dimz={truth.Xz(:,1:2)};
rel.out.ntrials=mean(c.ntrl);rel.out.ntrials_ev=c.ntrl';rel.out.nocc=12;
rel.out.elabels={'E1';'E2'};rel.out.glabels={'none'};
rel.out.er_var_ss1={num2cell(raw.b_sigma(:,1)+raw.r_id(:,:,3))};
rel.out.er_var_ss2={num2cell(raw.b_sigma(:,2)+raw.r_id(:,:,4))};
order=[3;1;8;5;2;7;4;6];id=arrayfun(@(p)sprintf('P%03d',p),order,'UniformOutput',false);
people=table(id,order,truth.z(order),truth.z2(order),3*ones(8,1),2*ones(8,1), ...
    2.5*ones(8,1),8*ones(8,1),8*ones(8,1), ...
    'VariableNames',{'id','id2','z1','z2','trls1','trls2','trls','occs1','occs2'});
rel.out.ssinfo={people};
end
