classdef TestGammaDynamicTwoFacetModel < PsyRATTestBase
    %New-design guards, long-format routing and explicit target disclosure.
    methods (Test)
        function defaultIsLsAndBothLevelsShareLikelihood(t)
            tbl = localData();
            a = localEmit(t,tbl,1,{});
            b = localEmit(t,tbl,2,{});
            t.verifyEqual(a,b);
            %The emitted program samples cell coordinates (the plain program of the
            %builder, rewritten by psyrat_gamma_trt_cellcoord).
            t.verifySubstring(a,'matrix<multiplier=17.3>[NSUB,NOCC] u_po1;');
            t.verifySubstring(a,'matrix<multiplier=17.3>[NSUB,NOCC] u_po2;');
            t.verifySubstring(a,'matrix<multiplier=17.3>[NSUB,2] w_disp;');
            t.verifySubstring(a,'  cell_total1 = mu_prior_center[1]+cell[,1:NOCC]*occasion_basis'';');
            t.verifySubstring(a,'target += coordinate_log_density;');
            t.verifySubstring(a,'target += level_log_prior;');
            t.verifySubstring(a,'nu = 2 * square(mu ./ sigma);');
            t.verifySubstring(a,'matrix[NSUB,4] r_id;');
            t.verifySubstring(a,'      r_id[p] = random_part[p]-append_col(interaction'',[0,0]);');
            for gone={'z_id','z_occ','r_trl','r_tid','r_oid','r_to','w_occ','w_oid','S_dev','B[','Q0'}
                %names that begin here; cr_trl or cor_tid are other variables
                at=regexp(a,['(?<![A-Za-z_])' regexptranslate('escape',gone{1})],'once');
                t.verifyEmpty(at,sprintf('The emitted program still contains %s.',gone{1}));
            end
            t.verifySubstring(a,'target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);');
            t.verifyFalse(contains(a,'log_abs_drdz'));
            t.verifyFalse(contains(a,'rho_e'));
            t.verifyFalse(contains(a,'b_nu'));
        end
        function threadedKernelKeepsTheReceivedLikelihoodAndTheSamePrior(t)
            previous=getenv('PSYRAT_FORCE_AVAILABLE_CORES');
            cleanup=onCleanup(@()setenv('PSYRAT_FORCE_AVAILABLE_CORES',previous)); %#ok<NASGU>
            setenv('PSYRAT_FORCE_AVAILABLE_CORES','4');
            code=localEmit(t,localData(),2,{'withinchain',2});
            t.verifySubstring(code,'      lp += scaled_chi_square_lpdf(meas[n] | mu[n], nu[n]);');
            t.verifySubstring(code,'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);');
            t.verifySubstring(code,'vector[2] mu_prior_center;');
            t.verifySubstring(code,'vector[2] log_sigma_prior_center;');
            t.verifySubstring(code,'if (max(abs(Xdim[n]-Xdim[first_row[ID[n],e]])) != 0) reject(');
            %Apart from the likelihood the two programs are the same from the parameters on,
            %line by line.
            tail=@(text) strtrim(regexp(text(strfind(text,[newline 'parameters {']):end),'\n','split'));
            plain=tail(localEmit(t,localData(),2,{})); threaded=tail(code);
            ownPlain=startsWith(plain,{'// likelihood including all constants. ','// program is the gamma density with shape nu/2 ', ...
                'target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);'});
            ownThreaded=ismember(threaded,{'// likelihood including all constants (statement of the source program)', ...
                'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);'});
            t.verifyEqual([nnz(ownPlain),nnz(ownThreaded)],[3 2]);
            t.verifyEqual(threaded(~ownThreaded),plain(~ownPlain));
        end
        function suppliedPriorsReachTheEmittedProgram(t)
            p=struct('gamma',struct('mu_center',1.25,'mu_sd',.75, ...
                'sigma_center',-.625,'sigma_sd',.25,'sig_u',.4,'lkj',2, ...
                'b',.375,'b_sigma',.125,'dynamic_trt_tail_scale',1.5));
            code=localEmit(t,localData(),1,{'priors',p});
            %Intercepts of the log mean: spread of the population means, regression and
            %prior draw. Slopes: their scale in the design and back.
            t.verifySubstring(code,'  matrix[2,2] S_mean = add_diag(S_T/NTRL+S_occ/NOCC,square(0.75));');
            t.verifySubstring(code,'  for (e in 1:2) b[e] = normal_rng(mu_prior_center[e],0.75);');
            t.verifySubstring(code,'add_diag(S_level,square(0.75)),level_total-b-level);');
            t.verifySubstring(code,'  b += square(0.75)*weight;');
            t.verifySubstring(code,'  slope_design[p][1,1:N_MOD] = 0.375*sqrt(NOCC)*x_person[p];');
            t.verifySubstring(code,'  mean_slope = 0.375*to_matrix(population[(2*NOCC+1):N_POP],N_MOD,2);');
            %Intercepts and slopes of the log residual SD.
            t.verifySubstring(code,'vector[N_MOD+1] disp_prior_sd = append_row(0.25,rep_vector(0.125,N_MOD));');
            %Ruling R2: the intercept prior centers are data for these analyses;
            %the fixed-center fields do not reach the program.
            t.verifySubstring(code,'vector[N_MOD+1] prior_mean = append_row(log_sigma_prior_center[j],rep_vector(0,N_MOD));');
            t.verifyFalse(contains(code,'1.25')); t.verifyFalse(contains(code,'0.625'));
            t.verifySubstring(code,'sd_id[1] ~ student_t(3, 0, 0.4);');
            t.verifySubstring(code,'L_id ~ lkj_corr_cholesky(2);');
            t.verifyFalse(contains(code,'b_dim ~ normal('));
            t.verifyFalse(contains(code,'b_sigma_dim ~ normal('));
            t.verifySubstring(code,'target += -dot_self(square(sd_id / 1.5));');
        end
        function orthonormalCoordinatesAreEmitted(t)
            code=localEmit(t,localData(),2,{});
            %Trial totals and the trial-by-occasion grid keep the symmetric partial
            %noncentering, with centers at the estimates from the scores. Person-by-trial
            %effects and cells are drawn given what the scores say about them, and the
            %population values before them.
            t.verifySubstring(code,'facet_partial(w_trl,sqrt(diagonal(S_T)),corr_factor(S_T),cr_trl,pull_trl);');
            t.verifySubstring(code,'facet_partial(w_to,sd_to,L_to,cr_to,pull_to);');
            t.verifySubstring(code,'level_effects(w_tid,v,level_information(level_info,rho),sd_tid,L_tid);');
            t.verifySubstring(code,'matrix[NTRL,2] d_trl = zero_sum(mapped_trl[,1:2]);');
            t.verifySubstring(code,'centered_grid(mapped_to[,1],NTRL,NOCC)');
            t.verifySubstring(code,'    T[p] = whitening(cell_factor,FC[,1:(2*NOCC)]);');
            t.verifySubstring(code,'out[i] = H[i] - sums/(N+sqrt(N));');
            t.verifySubstring(code,'out[N] = -sums/sqrt(N);');
            t.verifyFalse(contains(code,'while ('));
        end
        function asymmetricPriorRoundingPreservesFourNormalFamilies(t)
            requested=[1.23456789 .71234567;-.91876543 .42345678;0 .31234567;0 .18765432];
            p=struct('gamma',struct('mu_center',requested(1,1),'mu_sd',requested(1,2), ...
                'sigma_center',requested(2,1),'sigma_sd',requested(2,2), ...
                'b',requested(3,2),'b_sigma',requested(4,2)));
            code=localEmit(t,localData(),2,{'priors',p});
            %Six significant digits of every SD reach the program, and neither center does.
            t.verifyFalse(contains(code,sprintf('%.5g',requested(1,1))));
            t.verifyFalse(contains(code,sprintf('%.5g',-requested(2,1))));
            t.verifySubstring(code,sprintf('b[e] = normal_rng(mu_prior_center[e],%g);',requested(1,2)));
            t.verifySubstring(code,sprintf('disp_prior_sd = append_row(%g,rep_vector(%g,N_MOD));',requested(2,2),requested(4,2)));
            t.verifySubstring(code,sprintf('mean_slope = %g*to_matrix(',requested(3,2)));
            t.verifyFalse(contains(code,'b ~ normal('));t.verifyFalse(contains(code,'b_sigma ~ normal('));
            t.verifyFalse(contains(code,'b_dim ~ normal('));t.verifyFalse(contains(code,'b_sigma_dim ~ normal('));
        end
        function dataDerivedInterceptCentersEnterAsData(t)
            %Ruling R2: the prior centers of the four intercepts are data,
            %derived from each event's sample mean (log mean; that plus
            %0.5*log(2/18) for the log residual SD). Expected values are
            %computed here from the table, to the seven significant digits
            %the data writer transmits.
            tbl=localData(); isA=strcmp(tbl.event,'A');
            quantize=@(v)arrayfun(@(x)str2double(sprintf('%e',x)),v);
            logmean=[log(mean(tbl.meas(isA)));log(mean(tbl.meas(~isA)))];
            for ss=[1 2]
                [code,d]=localEmit(t,tbl,ss,{});
                block=regexp(code,'(?s)\ndata \{(.*?)\ntransformed data \{','tokens','once');
                t.assertNotEmpty(block);
                t.verifySubstring(block{1},'vector[2] mu_prior_center;');
                t.verifySubstring(block{1},'vector[2] log_sigma_prior_center;');
                t.verifySubstring(code,'  for (e in 1:2) level_total[e] = mu_prior_center[e]+population[(e-1)*NOCC+1]/sqrt(NOCC);');
                t.verifySubstring(code,'vector[N_MOD+1] prior_mean = append_row(log_sigma_prior_center[j],rep_vector(0,N_MOD));');
                t.verifyFalse(contains(code,'1.70475'));
                t.verifyFalse(contains(code,'0.606136'));
                t.assertTrue(isfield(d,'mu_prior_center')&&isfield(d,'log_sigma_prior_center'));
                t.verifyEqual(d.mu_prior_center,quantize(logmean));
                t.verifyEqual(d.log_sigma_prior_center,quantize(logmean+0.5*log(2/18)));
            end
        end
        function rescaledScoresMoveTheCentersAndNotTheProgram(t)
            %The program text is unit-free; only the data-derived centers move.
            tbl=localData(); [code0,d0]=localEmit(t,tbl,1,{});
            scaled=tbl; scaled.meas=1e-12*tbl.meas;
            [code1,d1]=localEmit(t,scaled,1,{});
            t.verifyEqual(code1,code0);
            t.verifyEqual(d1.mu_prior_center-d0.mu_prior_center,log(1e-12)*[1;1],'AbsTol',1e-5);
            t.verifyEqual(d1.log_sigma_prior_center-d0.log_sigma_prior_center,log(1e-12)*[1;1],'AbsTol',1e-5);
        end
        function customFixedCentersChangeNeitherProgramNorDataAndAreAnnounced(t)
            tbl=localData(); [code0,d0]=localEmit(t,tbl,1,{});
            p=struct('gamma',struct('mu_center',1.25,'sigma_center',-.625));
            [code1,d1]=localEmit(t,tbl,1,{'priors',p});
            t.verifyEqual(code1,code0); t.verifyEqual(d1,d0);
            %The notice, promoted to an error so that it cannot be missed here.
            state=warning('error','psyrat:gammaDiffTrtCentersIgnored');
            restore=onCleanup(@()warning(state)); %#ok<NASGU>
            args=localArgs(tbl,1);
            t.verifyError(@()psyrat_computevarcomp(args{:},'priors',p),'psyrat:gammaDiffTrtCentersIgnored');
        end
        function eachStratumGetsItsOwnCenters(t)
            %Strata are fitted separately. The snapshot hook captures the first
            %stratum, whose centers must come from its own rows and not from
            %the pooled table.
            a=localData(); a.group=repmat({'A'},height(a),1);
            b=localData(); b.group=repmat({'B'},height(b),1); b.meas=50*b.meas;
            [~,d]=localEmit(t,[a;b],1,{});
            isA=strcmp(a.event,'A');
            own=[log(mean(a.meas(isA)));log(mean(a.meas(~isA)))];
            t.verifyEqual(d.mu_prior_center,own,'AbsTol',1e-6);
        end
        function nonPositiveScoresAreRefusedByThePreflightBeforeEmission(t)
            %log(0) has no center. In the pipeline the preflight refuses such a
            %table before any program is written; the helper's own guard is
            %tested in TestGammaDifftrtCenters.
            tbl=localData(); tbl.meas(3)=0; args=localArgs(tbl,1);
            file=[tempname '.stan']; previous=getenv('PSYRAT_EMIT_MODEL_FILE');
            cleanup=onCleanup(@()localCleanup(file,previous,'',getenv('PSYRAT_EMIT_DATA_FILE'))); %#ok<NASGU>
            setenv('PSYRAT_EMIT_MODEL_FILE',file);
            t.verifyError(@()psyrat_computevarcomp(args{:}),'meas:notpositive');
            t.verifyFalse(isfile(file));
        end
        function unusableFixedCentersAreIgnoredToo(t)
            %The two fixed-center fields are not read by these analyses, so
            %even a value no prior could use leaves program and data unchanged.
            tbl=localData(); [code0,d0]=localEmit(t,tbl,1,{});
            state=warning('off','psyrat:gammaDiffTrtCentersIgnored');
            restore=onCleanup(@()warning(state)); %#ok<NASGU>
            for v={NaN,Inf,'text',[1 2],[]}
                p=struct('gamma',struct('mu_center',v{1},'sigma_center',v{1}));
                [code1,d1]=localEmit(t,tbl,1,{'priors',p});
                t.verifyEqual(code1,code0); t.verifyEqual(d1,d0);
            end
        end
        function gaussianFamilyCarriesNoCenterData(t)
            %The Gaussian arm of the same designs has no centering convention.
            tbl=localData();
            for ss=[1 2]
                [~,d]=localEmitFamily(t,tbl,ss,'gaussian');
                t.verifyEqual(fieldnames(d)',{'NOBS','meas','X','KDIM','Xdim_vec','NSUB','ID', ...
                    'NTRL','TRL','NOCC','OCC','NTID','TID','NOID','OID','NTO','TO','meas1','meas2'});
            end
        end
        function nonconcurrentLogNuAndIncompleteConcurrentPairsAreRejected(t)
            tbl = localData(); args = localArgs(tbl,1);
            t.verifyError(@()psyrat_computevarcomp(args{:},'gammascale',1),'varargin:gammascale');
            t.verifyError(@()psyrat_computevarcomp(args{:},'diffrescor',2),'psyrat:gamma18Pairs');
            args = localArgs(tbl,2);
            t.verifyError(@()psyrat_computevarcomp(args{:},'gammascale',1),'varargin:gammascale');
        end
        function mismatchedOccasionIdentityIsRejectedBeforeSampling(t)
            tbl = localData();
            %Both events have the same NUMBER of occasions, but different sets.
            tbl.time(tbl.id==1 & strcmp(tbl.event,'B') & strcmp(tbl.time,'O2')) = {'O3'};
            args = localArgs(tbl,2);
            t.verifyError(@()psyrat_computevarcomp(args{:}),'varargin:gammaDiffTrtOccasions');
        end
        function twoDimensionsEmitBothSubmodels(t)
            tbl = localData(); tbl.dim2 = cos(tbl.id);
            code = localEmit(t,tbl,1,{});
            t.verifySubstring(code,'vector[KDIM] b_dim = to_vector(mean_slope'');');
            t.verifySubstring(code,'vector[KDIM] b_sigma_dim = to_vector(sd_slope'');');
        end
        function groupedOccasionsUseDenseLocalIndices(t)
            %The first alphabetical group has global occasions O2/O4; its
            %Stan indices must still be 1:2, including PO and OT mappings.
            a=localData(); a.group=repmat({'A'},height(a),1);
            a.time(strcmp(a.time,'O2'))={'O4'};
            a.time(strcmp(a.time,'O1'))={'O2'};
            b=localData(); b.group=repmat({'B'},height(b),1);
            b.time(strcmp(b.time,'O2'))={'O3'};
            b.id=b.id+8; b.dim1=b.dim1+8;
            for ss=[1 2]
                [~,d]=localEmit(t,[a;b],ss,{});
                t.verifyEqual(d.NOCC,2);
                t.verifyEqual(unique(d.OCC),[1;2]);
                t.verifyEqual(max(d.OID),d.NOID);
                t.verifyEqual(max(d.TO),d.NTO);
                t.verifyEqual(d.NSUB,8);
            end
        end
        function groupedLocalPersonIdsStandardizeSeparately(t)
            a=localData(); a.group=repmat({'A'},height(a),1);
            b=localData(); b.group=repmat({'B'},height(b),1);
            b.dim1=b.dim1+8; %IDs deliberately repeat across independent groups.
            allValues=(1:16)'; expected=(allValues-mean(allValues))/std(allValues);
            for ss=[1 2]
                [~,d]=localEmit(t,[a;b],ss,{});
                x=reshape(d.Xdim_vec,d.NOBS,d.KDIM);
                for p=1:8
                    t.verifyEqual(sum(x(d.ID==p,:),2), ...
                        repmat(expected(p),nnz(d.ID==p),1),'AbsTol',1e-13);
                end
            end
        end
        function twoDimensionDataColumnsMatchEventAndInteraction(t)
            a=localData(); a.dim2=cos(a.id);
            [~,d]=localEmit(t,a,2,{});
            t.verifyEqual(d.KDIM,6);
            x=reshape(d.Xdim_vec,d.NOBS,6);
            z1=((1:8)'-mean(1:8))/std(1:8);
            z2=(cos((1:8)')-mean(cos(1:8)))/std(cos(1:8));
            for e=1:2
                rows=d.X(:,e)==1; ids=d.ID(rows);
                t.verifyEqual(x(rows,[e e+2 e+4]), ...
                    [z1(ids) z2(ids) z1(ids).*z2(ids)],'AbsTol',1e-13);
                t.verifyEqual(x(rows,[3-e 5-e 7-e]),zeros(nnz(rows),3));
            end
        end
        function explicitTargetsAndRecoveryEvidenceTravel(t)
            rel = struct('family','gamma','gammascale',2,'analysis','ic_diff_dynrel_sserrvar_trt','out',struct());
            [target,stamp] = psyrat_gamma_difftrt_target(rel);
            t.verifyEqual(target,'population_marginal');
            rel.out.gamma_difftrt_target = stamp;
            lines = psyrat_provenance_lines(struct('rel',rel));
            joined = strjoin(lines,' ');
            t.verifySubstring(joined,'group D averaged 0.55');
            t.verifyFalse(contains(joined,'Development-only'));
            t.verifySubstring(joined,'nested shared ordinal trial');
            t.verifySubstring(joined,'not a fully person-conditioned');
            [~,typ] = psyrat_gamma_difftrt_target(rel,'typical_person');
            lines = psyrat_gamma_difftrt_lines(struct('gamma_difftrt_target',typ),true);
            t.verifySubstring(strjoin(lines,' '),'typical-person observation variance');
            t.verifyEmpty(psyrat_gamma_difftrt_lines(struct(),false));
            rel.family = 'gaussian';
            lines = psyrat_provenance_lines(struct('rel',rel));
            t.verifyFalse(contains(strjoin(lines,' '),'Gamma dynamic two-facet difference:'));
        end
    end
end
function args = localArgs(tbl,ss)
args = {'data',tbl,'family','gamma','dynrel',2,'diffest',2,'sserrvar',ss, ...
    'chains',1,'warmup',1,'sampling',1,'seed',20261113,'showgui',0,'verbose',1};
end
function [code,stan_data] = localEmitFamily(t,tbl,ss,family)
file = [tempname '.stan'];
previous = getenv('PSYRAT_EMIT_MODEL_FILE');
previousData=getenv('PSYRAT_EMIT_DATA_FILE'); datafile=[tempname '.mat'];
cleanup = onCleanup(@()localCleanup(file,previous,datafile,previousData)); %#ok<NASGU>
setenv('PSYRAT_EMIT_MODEL_FILE',file);
setenv('PSYRAT_EMIT_DATA_FILE',datafile);
args = localArgs(tbl,ss); args{4} = family;
t.assertEqual(args{3},'family');
t.verifyError(@()psyrat_computevarcomp(args{:}),'PsyRAT:emitModelOnly');
t.assertTrue(isfile(file)); code = fileread(file);
captured=load(datafile,'stan_data'); stan_data=captured.stan_data;
end
function [code,stan_data] = localEmit(t,tbl,ss,extra)
file = [tempname '.stan'];
previous = getenv('PSYRAT_EMIT_MODEL_FILE');
previousData=getenv('PSYRAT_EMIT_DATA_FILE'); datafile=[tempname '.mat'];
cleanup = onCleanup(@()localCleanup(file,previous,datafile,previousData)); %#ok<NASGU>
setenv('PSYRAT_EMIT_MODEL_FILE',file);
setenv('PSYRAT_EMIT_DATA_FILE',datafile);
args = localArgs(tbl,ss);
t.verifyError(@()psyrat_computevarcomp(args{:},extra{:}),'PsyRAT:emitModelOnly');
t.assertTrue(isfile(file)); code = fileread(file);
captured=load(datafile,'stan_data'); stan_data=captured.stan_data;
end
function localCleanup(file,previous,datafile,previousData)
setenv('PSYRAT_EMIT_MODEL_FILE',previous);
setenv('PSYRAT_EMIT_DATA_FILE',previousData);
if isfile(datafile); delete(datafile); end
if isfile(file); delete(file); end
end
function tbl = localData()
id=[]; event={}; time={}; meas=[]; dim1=[];
for p=1:8
    for o=1:2
        for e=1:2
            for k=1:(5+2*e)
                id(end+1,1)=p; %#ok<AGROW>
                event{end+1,1}=char('A'+e-1); %#ok<AGROW>
                time{end+1,1}=sprintf('O%d',o); %#ok<AGROW>
                meas(end+1,1)=exp(.1*p+.05*o+.03*k+.2*e); %#ok<AGROW>
                dim1(end+1,1)=p; %#ok<AGROW>
            end
        end
    end
end
tbl=table(id,event,time,meas,dim1);
end
