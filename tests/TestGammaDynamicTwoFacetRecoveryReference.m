classdef TestGammaDynamicTwoFacetRecoveryReference < PsyRATTestBase
    % Independent pins for the live validation generator, before expensive fits.
    methods (Test)
        function testVariancePrecisionProfileDoesNotRelaxScaleOrBoundedTargets(testCase)
            % LEGACY PIN, RECORDED HISTORY ONLY. The 2% rule and the stage-5
            % 5% profile no longer decide anything (spec section 3.1,
            % "Further requirements", first bullet); they feed the 'legacy_'
            % columns of the recovery report, and this test pins that those
            % columns are still computed as before. The method was renamed
            % from meanPrecisionLimit in Unit 7; its body is unchanged.
            old=struct();stage5=struct('varianceMeanPrecision',.05);
            variances={'z+0_O_event1','z+0_POT_contrast_variance', ...
                'z-1_observation_contrast_variance','z+1_typical_residual_event2', ...
                'P007_observation1','P007_residual2','conditional_P007_observation1'};
            for label=variances
                testCase.verifyTrue(PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(label{1}));
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.legacyMeanPrecisionLimit(label{1},old),.02);
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.legacyMeanPrecisionLimit(label{1},stage5),.05);
            end
            fixed={'sd_occ1','sigma_event1_at0','z+0_residual_contrast_SD', ...
                'P007_SEM_relative_kind1','P007_G_kind2','z+0_O_covariance', ...
                'coefficient_conditional_covariance.1.1'};
            for label=fixed
                testCase.verifyFalse(PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(label{1}));
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.legacyMeanPrecisionLimit(label{1},stage5),.02);
            end
        end

        function testExplicitCellCountsKeepProjectionSeparate(testCase)
            c=struct('nsub',2,'nocc',2,'ntrl',[50 50]);
            testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.cellTrialCounts(c),50*ones(2,2,2));
            c.cellTrialCounts=reshape(50:57,2,2,2);
            id={};time={};event={};
            for p=1:2,for o=1:2,for e=1:2
                n=c.cellTrialCounts(p,o,e);
                id=[id;repmat({sprintf('P%03d',p)},n,1)]; %#ok<AGROW>
                time=[time;repmat({sprintf('O%02d',o)},n,1)]; %#ok<AGROW>
                event=[event;repmat({sprintf('E%d',e)},n,1)]; %#ok<AGROW>
            end,end,end
            data=table(id,time,event);d=PsyRATGammaDynamicTwoFacetRecovery.designTruth(data,c);
            testCase.verifyEqual(d.cellTrials,c.cellTrialCounts);
            testCase.verifyEqual(d.personTrialsPerCell,[51 55;52 56]);
            testCase.verifyEqual(d.balancedProjectionTrials,[50 50]);
            testCase.verifyEqual(d.latentTrialLevels,57);
            testCase.verifyTrue(d.observedTrialCountsAreUnbalanced);
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.designTruth(data(2:end,:),c),'recovery:cellTrials');
            c.cellTrialCounts(1)=50.5;
            testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.cellTrialCounts(c),'recovery:cellTrials');
        end

        function testParticipantTrialCountIsTheMedianOverAttendedOccasions(testCase)
            % Owner ruling of 2026-11-16: a participant's trial count is the
            % median of that participant's counts over the occasions attended,
            % which is the rule production applies (psyrat_computevarcomp,
            % local_cellcounts). Three occasions with unequal counts separate
            % the median from the mean. Participant 2 misses the third
            % occasion, which must not enter as a count of zero.
            c=struct('nsub',2,'nocc',3,'ntrl',[50 50]);
            c.cellTrialCounts=cat(3,[50 52 60;51 53 70],[54 56 80;55 57 90]);
            id={};time={};event={};
            for p=1:2,for o=1:3,for e=1:2
                if p==2&&o==3, continue; end
                n=c.cellTrialCounts(p,o,e);
                id=[id;repmat({sprintf('P%03d',p)},n,1)]; %#ok<AGROW>
                time=[time;repmat({sprintf('O%02d',o)},n,1)]; %#ok<AGROW>
                event=[event;repmat({sprintf('E%d',e)},n,1)]; %#ok<AGROW>
            end,end,end
            data=table(id,time,event);d=PsyRATGammaDynamicTwoFacetRecovery.designTruth(data,c);
            testCase.verifyEqual(d.personOccasions,[3 3;2 2]);
            % Participant 1: medians 52 and 56 (the means are 54 and 63.3).
            % Participant 2, over its two occasions: 52 and 56.
            testCase.verifyEqual(d.personTrialsPerCell,[52 56;52 56]);
        end

        function testFullRetainedLengthPreservesOtherProtocols(testCase)
            main=PsyRATGammaDynamicTwoFacetRecovery.configuration('main',false);
            subject=PsyRATGammaDynamicTwoFacetRecovery.configuration('replicate',true);
            testCase.verifyEqual([main.sampling subject.sampling],[4000 4000]);
            testCase.verifyEqual([main.warmup subject.warmup],[1000 1000]);
            testCase.verifyEqual([main.seed subject.seed],[64127 64128]);
            testCase.verifyEqual([main.dataSeed subject.dataSeed],[29831 29832]);
            for regime={'sensitivity','sensitivity_tighter','few_occasions'}
                c=PsyRATGammaDynamicTwoFacetRecovery.configuration(regime{1},false);
                testCase.verifyEqual(c.sampling,1500);
            end
            pilot=PsyRATGammaDynamicTwoFacetRecovery.configuration('pilot',true);
            testCase.verifyEqual([pilot.warmup pilot.sampling],[250 250]);
        end

        function testTwoModeratorPredictorsUseInterleavedSlopeOrder(testCase)
            c=PsyRATGammaDynamicTwoFacetRecovery.configuration('replicate',true);
            c.nsub=8; c.nocc=2; c.ntrl=[3 2];
            [data,t]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            z1=t.z; z2=t.z2; interaction=z1.*z2;
            % Explicit planted equations, independent of localPredict/index slicing.
            mean1=log(8)+.18*z1+.07*z2+.04*interaction;
            mean2=log(6)-.10*z1+.09*z2-.03*interaction;
            scale1=log(1.8)-.12*z1+.06*z2-.02*interaction;
            scale2=log(1.4)+.16*z1-.05*z2+.04*interaction;
            testCase.verifyEqual(t.fixedLogMean,[mean1 mean2],'AbsTol',1e-14);
            testCase.verifyEqual(t.fixedLogSigma,[scale1 scale2],'AbsTol',1e-14);
            testCase.verifySize(data,[80 6]);
            testCase.verifyGreaterThan(min(data.meas),0);
        end

        function testSupportUnionComponentsReconstructTotalMoments(testCase)
            c=PsyRATGammaDynamicTwoFacetRecovery.configuration('main',false);
            cross=c.cor.*c.sd(:,1)'.*c.sd(:,2)';
            r=PsyRATGammaDynamicTwoFacetRecovery.components(c.b,reshape(c.sd,1,6,2), ...
                cross,c.b_sigma,c.scaleSD);
            v=sum(c.sd.^2,1); means=exp(c.b+.5*v);
            testCase.verifyEqual(reshape(sum(r.variance,2),1,2),means.^2.*expm1(v),'RelTol',1e-13);
            testCase.verifyEqual(sum(r.covariance),prod(means)*expm1(sum(cross)),'RelTol',1e-13);
            testCase.verifyEqual(r.residual,reshape(r.variance(:,7,:),1,2)+ ...
                exp(2*c.b_sigma+2*c.scaleSD.^2),'RelTol',1e-13);
        end

        function testExtractionPreservesJointDrawsWithTiesAndRepeatedStates(testCase)
            raw.b=[1 2;1 3;4 5;1 2];
            raw.b_sigma=[.1 .2;.3 .4;.5 .6;.1 .2];
            raw.r_id=reshape(1:32,4,2,4); raw.r_id(4,:,:)=raw.r_id(1,:,:);
            permutation=[4 2 3 1]; rel.out=struct(); fields=fieldnames(raw);
            for k=1:numel(fields)
                value=raw.(fields{k}); rel.out.(fields{k})={value(permutation,:,:)};
            end
            result=PsyRATGammaDynamicTwoFacetRecovery.extractionIdentity(rel,raw);
            testCase.verifyEqual(result.relative_error,zeros(3,1));
            % Marginal values alone cannot reveal a wrong joint permutation.
            value=rel.out.r_id{1}; rel.out.r_id={value([1 3 2 4],:,:)};
            broken=PsyRATGammaDynamicTwoFacetRecovery.extractionIdentity(rel,raw);
            testCase.verifyGreaterThan(max(broken.relative_error),0);
        end

        function testPriorSensitivityUsesIdenticalPlantedData(testCase)
            regimes={'main','sensitivity_tighter','sensitivity'};
            data=cell(1,3); truth=cell(1,3); state=rng;
            for k=1:3
                c=PsyRATGammaDynamicTwoFacetRecovery.configuration(regimes{k},false);
                c.nsub=8; c.nocc=2; c.ntrl=[3 2];
                [data{k},truth{k}]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            end
            testCase.verifyEqual(rng,state,'Generator changed the caller RNG state.');
            for k=2:3
                testCase.verifyEqual(data{k},data{1});
                testCase.verifyEqual(truth{k}.personEffects,truth{1}.personEffects);
                testCase.verifyEqual(truth{k}.facetEffects,truth{1}.facetEffects);
            end
            testCase.verifyEqual(cellfun(@(t)t.configuration.tailScale,truth),[1 .75 1.5]);
        end

        function testEverySubjectAllocationKeepsItsPrecisionGate(testCase)
            % The label categories are unchanged; since Unit 7 they select the
            % class of section 3.2 (policyClass), whose rule decides.
            for ending={'','_kind1','_kind2'}
                for quantity={'G','D','ICCg','ICCd'}
                    label=['P007_' quantity{1} ending{1}];
                    testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label), ...
                        'bounded_coefficient','All allocations are bounded coefficients.');
                    testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.policyClass(label), ...
                        'bounded','All allocations take the bounded rule of section 3.2.');
                end
                for quantity={'SEM_relative','SEM_absolute'}
                    label=['P007_' quantity{1} ending{1}];
                    testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label), ...
                        'positive_scale','All SEM allocations are positive scales.');
                    testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.policyClass(label), ...
                        'positive','All SEM allocations take the positive rule of section 3.2.');
                end
            end
            testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType('P007_observation1'),'positive_scale');
            testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType('P007_residual2'),'positive_scale');
            testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType('z+0_POT_covariance'),'signed_or_raw');
            testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.policyClass('z+0_POT_covariance'),'signed');
            for label={'sigma_event1_at0','sigma_event2_at0','z+0_POT_contrast_variance', ...
                    'z-1_observation_contrast_variance','z+1_typical_residual_contrast_variance'}
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label{1}), ...
                    'positive_scale','Displayed SD and contrast-variance means are positive scales.');
                testCase.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.policyClass(label{1}),'positive');
            end
        end

        function testWideStanCsvRetainsEveryKnownValue(testCase)
            filename=[tempname '.csv'];cleanup=onCleanup(@()delete(filename)); %#ok<NASGU>
            ncol=6367;names=arrayfun(@(k)sprintf('parameter.%d',k),1:ncol,'UniformOutput',false);
            expected=1e8+reshape(1:4*ncol,4,ncol)/8;
            fid=fopen(filename,'w');testCase.assertGreaterThanOrEqual(fid,0);
            for k=1:47,fprintf(fid,'# metadata line %d\n',k);end
            fprintf(fid,'%s\n',strjoin(names,','));
            fprintf(fid,'# Adaptation terminated\n# Diagonal metric\n# ');
            fprintf(fid,'1,',ones(1,ncol));fprintf(fid,'\n');
            for row=1:size(expected,1)
                line=sprintf('%.17g,',expected(row,:));line(end)=[];
                fprintf(fid,'%s\n',line);
            end
            fprintf(fid,'\n# Elapsed Time: 1 seconds (Warm-up)\n# 1 seconds (Sampling)\n# 2 seconds (Total)\n');
            fclose(fid);
            [actualNames,actual]=PsyRATGammaDynamicTwoFacetRecovery.readStanCsv(filename,4);
            testCase.verifyEqual(actualNames,names);
            testCase.verifyEqual(actual,expected);
        end

        function testStanCsvRejectsMalformedOrIncompleteData(testCase)
            filename=[tempname '.csv'];cleanup=onCleanup(@()delete(filename)); %#ok<NASGU>
            cases={ ...
                'a,b\n1,2,3\n',1,'recovery:csvShape'; ...
                'a,b\n1,\n',1,'recovery:csvNumeric'; ...
                'a,b\n1,no\n',1,'recovery:csvNumeric'; ...
                'a,b\n1,NaN\n',1,'recovery:csvNonfinite'; ...
                'a,b\n1,Inf\n',1,'recovery:csvNonfinite'; ...
                'a,b\n1,2\n',2,'recovery:csvRows'; ...
                'a,b\n1,2\n3,4\n',1,'recovery:csvRows'; ...
                'a,a\n1,2\n',1,'recovery:csvHeader'; ...
                'a,\n1,2\n',1,'recovery:csvHeader'; ...
                '1,2\n3,4\n',1,'recovery:csvHeader'; ...
                'a,b\n1,2junk\n',1,'recovery:csvNumeric'};
            for k=1:size(cases,1)
                fid=fopen(filename,'w');testCase.assertGreaterThanOrEqual(fid,0);
                fprintf(fid,'%s',sprintf(cases{k,1}));fclose(fid);
                testCase.verifyError(@()PsyRATGammaDynamicTwoFacetRecovery.readStanCsv(filename,cases{k,2}),cases{k,3});
            end
        end
    end
end
