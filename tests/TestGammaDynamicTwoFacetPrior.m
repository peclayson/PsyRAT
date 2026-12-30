classdef TestGammaDynamicTwoFacetPrior < PsyRATTestBase
    % Independent checks of the proper quartic-tail SD prior, its exact
    % rejection sampler, finite exponential-square moments and Stan coverage.
    % Numerical moment checks illustrate the analytically proved guarantee;
    % they do not prove posterior calibration or select the prior by data fit.
    methods (Test)
        function testProperPriorAndFiniteVarianceComponentMoments(testCase)
            for a = [.35 .5]
                for c = [.75 1 1.5]
                    Z = PsyRATGammaQuarticPriorReference.normalization(a,c);
                    testCase.verifyGreaterThan(Z,0);
                    testCase.verifyLessThan(Z,1);
                    for q = [1 2 4]
                        % q2 controls first moments of variance components;
                        % q4 controls their second moments under the prior.
                        m = PsyRATGammaQuarticPriorReference.expSquareMoment(a,c,q);
                        testCase.verifyTrue(isfinite(m));
                        testCase.verifyGreaterThan(m,1);
                        upper = 6*c^2+4;
                        finiteIntegral = integral(@(s) exp( ...
                            PsyRATGammaQuarticPriorReference.logKernel(s,a,c)+q*s.^2), ...
                            0,upper,'RelTol',1e-10,'AbsTol',1e-12)/Z;
                        testCase.verifyEqual(m,finiteIntegral,'RelTol',2e-8);
                    end
                end
            end
        end

        function testExactSamplerAgreesWithIndependentQuadrature(testCase)
            n = 100000; a=.5; c=1;
            [draws,info] = PsyRATGammaQuarticPriorReference.sample(n,a,c,75013);
            Z = PsyRATGammaQuarticPriorReference.normalization(a,c);
            se = sqrt(Z*(1-Z)/info.proposed);
            testCase.verifyLessThan(abs(info.acceptance-Z),6*se);
            for threshold = [.15 .4 .7 1]
                p = integral(@(s) exp( ...
                    PsyRATGammaQuarticPriorReference.logKernel(s,a,c)), ...
                    0,threshold,'RelTol',1e-11,'AbsTol',1e-12)/Z;
                se = sqrt(p*(1-p)/n);
                testCase.verifyLessThan(abs(mean(draws<=threshold)-p),6*se);
            end
            % Finite first and second moments allow an ordinary MCSE for this
            % transformed prior expectation. c1.5's larger moments need more
            % samples and are deliberately not asserted from a short run.
            value = exp(2*draws.^2);
            expected = PsyRATGammaQuarticPriorReference.expSquareMoment(a,c,2);
            second = PsyRATGammaQuarticPriorReference.expSquareMoment(a,c,4);
            mcse = sqrt((second-expected^2)/n);
            testCase.verifyLessThan(abs(mean(value)-expected),6*mcse);
        end

        function testTailScaleSensitivityIsExplicit(testCase)
            m = zeros(1,3); candidates=[.75 1 1.5];
            for k=1:3
                m(k)=PsyRATGammaQuarticPriorReference.expSquareMoment(.5,candidates(k),2);
            end
            testCase.verifyGreaterThan(min(diff(m)),0);
            priors=psyrat_default_priors();
            testCase.verifyEqual(priors.gamma.dynamic_trt_tail_scale,1);
            % A finite-moment guarantee does not say sensitivity is negligible.
            testCase.verifyGreaterThan(m(3)/m(1),2);
        end

        function testGammaLikelihoodEnvelope(testCase)
            % f(y|mu,sigma) <= mu/(sqrt(2*pi)*y*sigma), the envelope used in
            % the posterior-moment proof. Include very small/large shapes.
            for y = [.01 .7 20]
                for mu = [.03 1 15]
                    for sigma = [.02 .4 30]
                        shape=(mu/sigma)^2; rate=mu/sigma^2;
                        logpdf=shape*log(rate)-gammaln(shape)+(shape-1)*log(y)-rate*y;
                        envelope=log(mu)-log(sigma)-log(y)-.5*log(2*pi);
                        testCase.verifyLessThanOrEqual(logpdf-envelope,1e-10);
                    end
                end
            end
        end

        function testEmittedModelsRegularizeAllSdBlocksAtRequestedScale(testCase)
            for c=[.75 1 1.5]
                for threaded=[false true]
                    group=localEmitModel(c,1,threaded,true);
                    subject=localEmitModel(c,2,threaded,true);
                    testCase.verifyEqual(group,subject);
                    %The effects enter the density once, with their Jacobians and
                    %normalizing constants: the person-by-trial effects in
                    %level_log_prior, all others in coordinate_log_density.
                    testCase.verifyEqual(numel(strfind(group,'target += coordinate_log_density;')),1);
                    testCase.verifyEqual(numel(strfind(group,'target += level_log_prior;')),1);
                    testCase.verifyFalse(contains(group,'multi_normal'));
                    testCase.verifySubstring(group,'-0.5*(square(z1)+square(z2)+log(K))-log(2*pi())');
                    testCase.verifyFalse(contains(group,'log_abs_drdz'));
                    testCase.verifyFalse(contains(group,' ~ std_normal()'));

                    for name={'id','occ','trl','oid','tid','to'}
                        line=sprintf('target += -dot_self(square(sd_%s / %.17g));',name{1},c);
                        testCase.verifyEqual(numel(strfind(group,line)),1, ...
                            sprintf('Exactly one quartic penalty required for sd_%s.',name{1}));
                    end
                end
            end
            old=localEmitModel(1,1,false,false);
            testCase.verifyFalse(contains(old,'-dot_self(square(sd_'));
        end

        function testInvalidTailScaleFailsBeforeEmission(testCase)
            for value={0,-1,Inf,NaN,[1 2],1i,'bad',[]}
                testCase.verifyError(@() localEmitModel(value{1},1,false,true), ...
                    'varargin:gammaDiffTrtPrior');
            end
        end

        function testDefaultOccasionSdPriorIsHalfNormalAtRuledScale(testCase)
            % Owner ruling R1 (2026-11-16): half-normal(0, 0.15) core on both
            % occasion SDs; every other SD block keeps its half-t core, and the
            % quartic tail factor stays on all six blocks.
            for threaded=[false true]
                group=localEmitModel(1,1,threaded,true);
                subject=localEmitModel(1,2,threaded,true);
                testCase.verifyEqual(group,subject);
                testCase.verifyEqual(numel(strfind(group,'sd_occ ~ normal(0, 0.15);')),1);
                testCase.verifyFalse(contains(group,'sd_occ ~ student_t'));
                for name={'trl','tid','oid','to'}
                    testCase.verifyEqual(numel(strfind(group,sprintf('sd_%s ~ student_t(3, 0, 0.35);',name{1}))),1);
                end
                testCase.verifyEqual(numel(strfind(group,'target += -dot_self(square(sd_occ / 1));')),1);
                testCase.verifyEqual(numel(strfind(group,'L_occ ~ lkj_corr_cholesky(1);')),1);
            end
        end

        function testCollapsedProgramDiffersFromTheStageFiveProgramOnlyInTheRuledLines(testCase)
            % The collapsed program is the text from which the program of the
            % recorded fits was made. It is no longer built and is kept as a
            % fixture (plain and threaded). It is the program that produced the
            % archived stage-5 evidence, apart from the ruled lines: the
            % occasion-SD core (ruling R1) and the lines by which ruling R2 turned
            % the two fixed intercept centers into data and made the sampled
            % coefficient coordinates deviations from them. Undoing exactly those
            % lines must give back the archived program byte for byte, so no other
            % difference can hide.
            folder=fullfile(testCase.projectRoot(),'tests','fixtures','gamma_difftrt');
            undo={ ...
                'sd_occ ~ normal(0, 0.15);','sd_occ ~ student_t(3, 0, 0.35);'; ...
                sprintf('vector[2] mu_prior_center;  // data-derived prior center of each event log-mean intercept\n'),''; ...
                sprintf('vector[2] log_sigma_prior_center;  // data-derived prior center of each event log residual-SD intercept\n'),''; ...
                sprintf('  if (e<=2) prior_mean[first]=mu_prior_center[e];\n  else prior_mean[first]=log_sigma_prior_center[e-2];\n'), ...
                    sprintf('  prior_mean[first]=e<=2 ? 1.70475 : 0.60613600000000001;\n'); ...
                sprintf(['// F holds deviations from the prior center in the collapsed coordinates, so a\n' ...
                    '// chain starts at the data-derived centers whatever the measurement units.\n' ...
                    'matrix[NCOEF,4] F_center=to_matrix(A*prior_mean,NCOEF,4);\n']),''; ...
                'matrix[NSUB,4] total_person=U*(F+F_center)+d_id;','matrix[NSUB,4] total_person=U*F+d_id;'; ...
                'lpdf(to_vector(F) | rep_vector(0,DCOEF),qr_thin_R','lpdf(to_vector(F) | A*prior_mean,qr_thin_R'; ...
                'mdivide_left_tri_low(T'',to_vector(F));','mdivide_left_tri_low(T'',to_vector(F)-A*prior_mean);'};
            variants={'stage5_program.stan','collapsed_program.stan'; ...
                'stage5_program__threaded.stan','collapsed_program__threaded.stan'};
            for v=1:size(variants,1)
                code=fileread(fullfile(folder,variants{v,2}));
                for k=1:size(undo,1)
                    testCase.assertEqual(numel(strfind(code,undo{k,1})),1, ...
                        sprintf('Expected exactly one occurrence of the ruling-R2 text %d in %s.',k,variants{v,2}));
                    code=strrep(code,undo{k,1},undo{k,2});
                end
                testCase.verifyEqual(code,fileread(fullfile(folder,variants{v,1})));
            end
        end

        function testOccasionSdFamilyAndScaleReachStanAndSigOccIsNotRead(testCase)
            wider=localEmitModel(1,1,false,true,struct('dynamic_trt_occ_sd_scale',0.25));
            testCase.verifyEqual(numel(strfind(wider,'sd_occ ~ normal(0, 0.25);')),1);
            heavy=localEmitModel(1,1,false,true,struct('dynamic_trt_occ_sd_family','halft3','dynamic_trt_occ_sd_scale',0.5));
            testCase.verifyEqual(numel(strfind(heavy,'sd_occ ~ student_t(3, 0, 0.5);')),1);
            % The shared field that scales the occasion SD of the older designs
            % no longer reaches analyses 15/16.
            ignored=localEmitModel(1,1,false,true,struct('sig_occ',0.9));
            testCase.verifyEqual(ignored,localEmitModel(1,1,false,true));
        end

        function testInvalidOccasionSdPriorFailsBeforeEmission(testCase)
            for value={'cauchy','',1,{}}
                testCase.verifyError(@() localEmitModel(1,1,false,true, ...
                    struct('dynamic_trt_occ_sd_family',{value{1}})),'varargin:gammaDiffTrtPrior');
            end
            for value={0,-1,Inf,NaN,[1 2],'bad'}
                testCase.verifyError(@() localEmitModel(1,1,false,true, ...
                    struct('dynamic_trt_occ_sd_scale',{value{1}})),'varargin:gammaDiffTrtPrior');
            end
        end

        function testOccasionSdFieldsStayOutOfTheSharedBuilder(testCase)
            file=fullfile(testCase.projectRoot(),'subroutines','estimation','psyrat_computevarcomp.m');
            src=fileread(file);
            oldstart=strfind(src,'function stan_in = psyrat_build_stan_diff_trt_chisq(');
            testCase.assertEqual(numel(oldstart),1);
            oldremaining=src(oldstart:end);
            oldbuilder=oldremaining(1:regexp(oldremaining,'\nfunction ','once')-1);
            testCase.verifyFalse(contains(oldbuilder,'dynamic_trt_occ_sd'));
            testCase.verifyFalse(contains(oldbuilder,'psyrat_gamma_difftrt_occ_prior'));
        end

        function testSourceRegularizerIsConfinedToNewBuilder(testCase)
            file=fullfile(testCase.projectRoot(),'subroutines','estimation','psyrat_computevarcomp.m');
            src=fileread(file);
            start=strfind(src,'function stan_in = psyrat_build_stan_diffdynrel_trt_chisq(');
            testCase.assertEqual(numel(start),1);
            remaining=src(start:end);
            stop=regexp(remaining,'\nfunction ','once');
            builder=remaining(1:stop-1);
            testCase.verifyTrue(contains(builder,'dynamic_trt_tail_scale'));
            % The runtime capture test above verifies every emitted block.
            % This source check guards accidental placement in the
            % shared static builder, which would silently change old models.
            oldstart=strfind(src,'function stan_in = psyrat_build_stan_diff_trt_chisq(');
            oldremaining=src(oldstart:end);
            oldstop=regexp(oldremaining,'\nfunction ','once');
            oldbuilder=oldremaining(1:oldstop-1);
            testCase.verifyFalse(contains(oldbuilder,'dynamic_trt_tail_scale'));
        end
    end
end

function source=localEmitModel(tailScale,subjectLevel,threaded,dynamic,extraGamma)
% Public computevarcomp route with the existing no-fit emission hook; this
% proves the fixed hyperparameter reaches actual Stan instead of merely
% appearing in a source comment or a default-prior structure.
folder=tempname; mkdir(folder);
oldEmit=getenv('PSYRAT_EMIT_MODEL_FILE');
oldCores=getenv('PSYRAT_FORCE_AVAILABLE_CORES');
cleanup=onCleanup(@() localRestore(folder,oldEmit,oldCores)); %#ok<NASGU>
file=fullfile(folder,'model.stan');
setenv('PSYRAT_EMIT_MODEL_FILE',file);
setenv('PSYRAT_FORCE_AVAILABLE_CORES','4');
ids={}; events={}; times={}; response=[]; dim=[];
for p=1:12
    z=-1+2*(p-1)/11;
    for e=1:2
        for o=1:2
            for t=1:4
                ids{end+1,1}=sprintf('P%02d',p); %#ok<AGROW>
                events{end+1,1}=sprintf('E%d',e); %#ok<AGROW>
                times{end+1,1}=sprintf('O%d',o); %#ok<AGROW>
                response(end+1,1)=5+.1*t+.3*o+.5*z+.2*e; %#ok<AGROW>
                dim(end+1,1)=z; %#ok<AGROW>
            end
        end
    end
end
data=table(ids,response,events,times,'VariableNames',{'id','meas','event','time'});
if dynamic, data.dim1=dim; end
priors=struct('gamma',struct('dynamic_trt_tail_scale',tailScale));
if nargin >= 5
    % further priors.gamma fields for this emission
    names=fieldnames(extraGamma);
    for k=1:numel(names), priors.gamma.(names{k})=extraGamma.(names{k}); end
end
args={'data',data,'family','gamma','gammascale',2,'diffest',2, ...
    'diffrescor',1,'sserrvar',subjectLevel,'dynrel',1+dynamic, ...
    'chains',1,'sampling',1,'warmup',1,'seed',4517,'showgui',0,'verbose',1, ...
    'withinchain',1+threaded,'priors',priors,'cmdstanoutdir',folder};
try
    evalc('psyrat_computevarcomp(args{:});');
    error('priorTest:unexpectedFit','Emission hook did not stop before fitting.');
catch failure
    if ~strcmp(failure.identifier,'PsyRAT:emitModelOnly'), rethrow(failure); end
end
source=fileread(file);
end

function localRestore(folder,oldEmit,oldCores)
setenv('PSYRAT_EMIT_MODEL_FILE',oldEmit);
setenv('PSYRAT_FORCE_AVAILABLE_CORES',oldCores);
if isfolder(folder), rmdir(folder,'s'); end
end
