classdef PsyRATGammaDynamicTwoFacetRecovery
    % Independent live validation for Gamma LS dynamic two-facet differences.
    % The generator, support-union moments, and exact cell-overlap coefficient
    % algebra never call a production variance or reliability converter.
    % All raw chains and reports survive both successful and failed checks.
    %
    % NUMERICAL ADEQUACY: WHICH RULES DECIDE (Unit 7, 2026-11-19).
    % The release specification (R4_SPEC_CONSOLIDATED.md, section 3.1,
    % "Further requirements", first bullet) requires this helper to use the
    % policy of section 3.2 before any scored evidence is collected.
    %   THE DECISION. report.sampling_ok =
    %   samplingDecision(report.sampler, report.gate_passed), which is true
    %   only when report.sampler.passed and report.gate_passed are both a
    %   logical true. It takes no other input. Only the production gate,
    %   psyrat_gamma_difftrt_gate run on the fitted result, decides the
    %   precision of the reported quantities. Its gated set is that of
    %   section 3.2 (hyperparameters, surface at the reference profile and
    %   the grid corners, variance table, participant table, joint log
    %   likelihoods), with the endpoint rule at printed endpoints only.
    %   report.sampler is the helper's own reading of Part 1 (divergences,
    %   tree-depth saturation, per-chain E-BFMI through psyrat_nuts_diag)
    %   from the CONFIGURED tree-depth limit c.maxTreeDepth. It is not the
    %   gate's Part 1, which also checks the limit recorded with the fit,
    %   CmdStan's echo of it, and that no observed depth exceeds it.
    %   sampling_ok is protected against that gap because it also requires
    %   the gate.
    %   DESCRIPTION ONLY. For each of the helper's own recovery targets the
    %   report also holds a policy row (columns policy_*, c_*,
    %   policy_row_ok; report.policy_rows_all_ok): psyrat_mcmc_precision
    %   with the thresholds of psyrat_gamma_difftrt_policy (none retyped),
    %   applied as if every target's 95% interval were printed. The helper's
    %   target list is WIDER than the gated set of section 3.2 (the +/-1
    %   moderator grid, typical-person rows off zero, projection rows,
    %   per-person observation and residual rows, the residual contrast SD),
    %   so these rows describe the Monte Carlo precision of the helper's
    %   targets and decide nothing.
    % The standardized error of a planted value is centered on the posterior
    % MEAN (every number the toolbox prints is a posterior mean).
    % The earlier acceptance definitions (the 2% rule, the stage-5 5% rule
    % and the median-centered standardized error) are still computed exactly
    % as before, but only as RECORDED HISTORY under names that begin with
    % 'legacy'. No decision reads them.
    methods (Static)
        function c = configuration(regime, subjectLevel)
            if nargin < 2, subjectLevel = false; end
            c = struct('regime',regime,'subjectLevel',logical(subjectLevel), ...
                'nsub',80,'nocc',12,'ntrl',[18 14], ...
                'chains',4,'warmup',1000,'sampling',1500,'seed',64127, ...
                'dataSeed',29831,'maxTreeDepth',12,'adaptDelta',.95,'tailScale',1,'ndim',1,'verbose',2);
            c.b = log([8 6]); c.b_sigma = log([1.8 1.4]);
            c.b_dim = [.18 -.10]; c.b_sigma_dim = [-.12 .16];
            % Rows P,O,T,PO,PT,OT. Distinct magnitudes expose facet swaps.
            c.sd = [.18 .24;.10 .14;.16 .12;.12 .18;.21 .15;.07 .10];
            c.scaleSD = [.22 .30];
            c.cor_id = [1 .35 -.20 .10;.35 1 .05 -.15; ...
                -.20 .05 1 .25;.10 -.15 .25 1];
            c.cor = [.35 -.25 .30 .40 -.20 .35];
            switch regime
                case 'main'
                    c.sampling=4000; % Prospective full validation after the 2D pilot.
                case 'replicate'
                    c.sampling=4000;
                    c.dataSeed=29832; c.seed=64128; c.ndim=2;
                    % Interleaved [e1z1,e2z1,e1z2,e2z2,e1interaction,e2interaction].
                    c.b_dim=[.18 -.10 .07 .09 .04 -.03];
                    c.b_sigma_dim=[-.12 .16 .06 -.05 -.02 .04];
                case 'few_occasions', c.nocc=3; c.dataSeed=29833; c.seed=64129;
                case 'sensitivity', c.tailScale=1.5; c.seed=64130;
                case 'sensitivity_tighter', c.tailScale=.75; c.seed=64131;
                case 'pilot'
                    c.nsub=32; c.nocc=8; c.ntrl=[10 8];
                    c.warmup=250; c.sampling=250;
                otherwise, error('recovery:regime','Unknown recovery regime.');
            end
        end

        function [data, truth] = simulate(c)
            previous = rng; cleanup=onCleanup(@() rng(previous)); %#ok<NASGU>
            rng(c.dataSeed,'twister');
            z=linspace(-1.8,1.8,c.nsub)'; z=(z-mean(z))/std(z);
            z2=[]; Xz=z;
            if c.ndim==2
                z2=randn(c.nsub,1); z2=z2-mean(z2);
                z2=z2-z*(z'*z2)/(z'*z); z2=z2/std(z2);
                Xz=[z z2 z.*z2];
            end
            % Consume the original auxiliary draws before any override so an
            % unchanged configuration retains its exact historical dataset.
            if isfield(c,'moderatorProfiles')
                assert(~isfield(c,'moderatorPerturbation'),'recovery:moderators', ...
                    'Specify profiles or a perturbation, not both.');
                profiles=c.moderatorProfiles;
                assert(isnumeric(profiles)&&isreal(profiles)&& ...
                    isequal(size(profiles),[c.nsub c.ndim])&&all(isfinite(profiles),'all')&& ...
                    all(std(profiles,0,1)>0),'recovery:moderators','Invalid moderator profiles.');
                profiles=(profiles-mean(profiles,1))./std(profiles,0,1);
                z=profiles(:,1); Xz=z;
                if c.ndim==2, z2=profiles(:,2); Xz=[z z2 z.*z2]; end
            elseif isfield(c,'moderatorPerturbation')
                delta=c.moderatorPerturbation;
                assert(c.ndim==2&&isnumeric(delta)&&isreal(delta)&&isscalar(delta)&& ...
                    isfinite(delta)&&delta>=0,'recovery:moderators','Invalid moderator perturbation.');
                z2=z+delta*z2; z2=(z2-mean(z2))/std(z2);
                Xz=[z z2 z.*z2];
            end
            sd=[c.sd(1,:) c.scaleSD];
            u=randn(c.nsub,4)*chol((sd'*sd).*c.cor_id);
            cellTrials=PsyRATGammaDynamicTwoFacetRecovery.cellTrialCounts(c);
            trialLevels=max(cellTrials(:));
            sizes=[c.nocc trialLevels c.nsub*c.nocc ...
                c.nsub*trialLevels c.nocc*trialLevels];
            effects=cell(1,5);
            for j=1:5
                covar=(c.sd(j+1,:)'*c.sd(j+1,:)).*[1 c.cor(j+1);c.cor(j+1) 1];
                effects{j}=randn(sizes(j),2)*chol(covar);
            end
            nr=sum(cellTrials(:));
            id=cell(nr,1); event=id; time=id; meas=zeros(nr,1); dim1=meas; dim2=meas;
            fixedLogMean=zeros(c.nsub,2); fixedLogSigma=fixedLogMean;
            row=0;
            for p=1:c.nsub
                fixedMean=localPredict(c.b,c.b_dim,Xz(p,:));
                fixedScale=localPredict(c.b_sigma,c.b_sigma_dim,Xz(p,:));
                fixedLogMean(p,:)=fixedMean; fixedLogSigma(p,:)=fixedScale;
                for o=1:c.nocc
                    for e=1:2
                        sigma=exp(fixedScale(e)+u(p,e+2));
                        for t=1:cellTrials(p,o,e)
                            row=row+1;
                            logmu=fixedMean(e)+u(p,e)+ ...
                                effects{1}(o,e)+effects{2}(t,e)+ ...
                                effects{3}((p-1)*c.nocc+o,e)+ ...
                                effects{4}((p-1)*trialLevels+t,e)+ ...
                                effects{5}((o-1)*trialLevels+t,e);
                            mu=exp(logmu);
                            % randg is base MATLAB; exact continuous Gamma.
                            meas(row)=randg((mu/sigma)^2)*(sigma^2/mu);
                            id{row}=sprintf('P%03d',p); event{row}=sprintf('E%d',e);
                            time{row}=sprintf('O%02d',o); dim1(row)=z(p);
                            if c.ndim==2, dim2(row)=z2(p); end
                        end
                    end
                end
            end
            assert(all(isfinite(meas)&meas>0),'recovery:generator','Invalid Gamma sample.');
            data=table(id,meas,event,time,dim1);
            if c.ndim==2, data.dim2=dim2; end
            truth=struct('configuration',c,'z',z,'z2',z2,'Xz',Xz, ...
                'fixedLogMean',fixedLogMean,'fixedLogSigma',fixedLogSigma, ...
                'personEffects',u,'facetEffects',{effects});
            if isfield(c,'retainedCells')
                [data,truth]=PsyRATGammaDynamicTwoFacetRecovery.retainCells(data,truth,c.retainedCells);
            else
                truth.design=PsyRATGammaDynamicTwoFacetRecovery.designTruth(data,c);
            end
        end

        function [rel, truth, report] = run(c, destination)
            assert(~isfolder(destination),'recovery:overwrite','Use a fresh evidence directory.');
            [data,truth]=PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            [rel,truth,report]=PsyRATGammaDynamicTwoFacetRecovery.runPrepared(c,data,truth,destination);
        end

        function [data, truth] = retainCells(data,truth,mask)
            % Drop whole matched cells after generation; preserve the saved
            % observations, effects, and within-cell ordinal trial alignment.
            c=truth.configuration;
            assert(islogical(mask)&&isequal(size(mask),[c.nsub c.nocc])&& ...
                all(any(mask,2))&&all(any(mask,1)),'recovery:cellMask', ...
                'The logical mask must retain every person and occasion identity.');
            keep=false(height(data),1);
            for p=1:c.nsub
                occasions=arrayfun(@(o)sprintf('O%02d',o),find(mask(p,:)),'UniformOutput',false);
                keep=keep|(strcmp(data.id,sprintf('P%03d',p))&ismember(data.time,occasions));
            end
            data=data(keep,:); truth.configuration.retainedCells=mask;
            truth.design=PsyRATGammaDynamicTwoFacetRecovery.designTruth(data,truth.configuration);
            assert(isequal(truth.design.retainedCells,mask),'recovery:cellMask','Mask differs from actual cells.');
        end

        function counts = cellTrialCounts(c)
            % Explicit observation counts are separate from the balanced
            % D-study projection c.ntrl; neither is an irregular-mean formula.
            counts=repmat(reshape(c.ntrl,1,1,2),c.nsub,c.nocc,1);
            if isfield(c,'cellTrialCounts')
                counts=c.cellTrialCounts;
                assert(isnumeric(counts)&&isreal(counts)&& ...
                    isequal(size(counts),[c.nsub c.nocc 2])&& ...
                    all(isfinite(counts(:))&counts(:)>=1&counts(:)==fix(counts(:))), ...
                    'recovery:cellTrials','Explicit cell trial counts must be positive integers with dimensions P by O by event.');
            end
        end

        function design = designTruth(data,c)
            % Count raw identities independently of production preprocessing.
            ids=arrayfun(@(p)sprintf('P%03d',p),1:c.nsub,'UniformOutput',false);
            occasions=arrayfun(@(o)sprintf('O%02d',o),1:c.nocc,'UniformOutput',false);
            [validP,p]=ismember(data.id,ids); [validO,o]=ismember(data.time,occasions);
            [validE,e]=ismember(data.event,{'E1','E2'});
            assert(all(validP&validO&validE),'recovery:identity', ...
                'Unrecognized raw participant, occasion, or event identity.');
            counts=accumarray([p o e],1,[c.nsub c.nocc 2]);
            present=counts>0;
            assert(isequal(present(:,:,1),present(:,:,2))&&all(any(present(:,:,1),2))&& ...
                all(any(present(:,:,1),1)),'recovery:cellMask','Both events must retain matched cells and all identities.');
            expectedCounts=PsyRATGammaDynamicTwoFacetRecovery.cellTrialCounts(c);
            for e=1:2
                eventCounts=counts(:,:,e);
                expectedEventCounts=expectedCounts(:,:,e);
                assert(all(eventCounts(present(:,:,e))==expectedEventCounts(present(:,:,e))), ...
                    'recovery:cellTrials','Actual cell trial counts differ from the explicit sampling design.');
            end
            personOccasions=reshape(sum(present,2),c.nsub,2);
            % A participant's trial count is the median of that participant's
            % counts over the occasions attended, per event. This is the rule
            % production applies (psyrat_computevarcomp, local_cellcounts) and
            % the owner's ruling of 2026-11-16. A mean agrees with it only at
            % two occasions or with equal counts. An occasion the participant
            % did not attend does not enter as a count of zero.
            personTrials=zeros(c.nsub,2);
            for person=1:c.nsub
                for e=1:2
                    personTrials(person,e)=median(counts(person,present(person,:,e),e));
                end
            end
            design=struct('cellTrials',counts,'retainedCells',present(:,:,1), ...
                'personOccasions',personOccasions,'personTrialsPerCell',personTrials, ...
                'globalOccasions',nnz(any(present(:,:,1),1)), ...
                'scope','Balanced D-study projections; not an exact irregular-data mean variance.');
            if isfield(c,'cellTrialCounts')
                design.balancedProjectionTrials=c.ntrl;
                design.latentTrialLevels=max(expectedCounts(:));
                design.observedTrialCountsAreUnbalanced=numel(unique(counts(counts>0)))>1;
            end
        end

        function [rel, truth, report] = runPrepared(c,data,truth,destination)
            % Used for saved-baseline subsets without generating new outcomes.
            assert(~isfolder(destination),'recovery:overwrite','Use a fresh evidence directory.');
            for f={'nsub','nocc','ntrl','ndim','dataSeed','b','b_sigma','b_dim', ...
                    'b_sigma_dim','sd','scaleSD','cor_id','cor'}
                assert(isfield(truth.configuration,f{1})&& ...
                    isequal(c.(f{1}),truth.configuration.(f{1})), ...
                    'recovery:preparedTruth','Prepared generative configuration changed: %s.',f{1});
            end
            assert(isfield(c,'cellTrialCounts')==isfield(truth.configuration,'cellTrialCounts'), ...
                'recovery:preparedTruth','Prepared sampling-count specification changed.');
            if isfield(c,'cellTrialCounts')
                assert(isequal(c.cellTrialCounts,truth.configuration.cellTrialCounts), ...
                    'recovery:preparedTruth','Prepared cell trial counts changed.');
            end
            for p=1:c.nsub
                rows=strcmp(data.id,sprintf('P%03d',p));
                assert(any(rows)&&all(data.dim1(rows)==truth.z(p)), ...
                    'recovery:preparedTruth','Prepared moderator and planted truth disagree.');
                if c.ndim==2
                    assert(all(data.dim2(rows)==truth.z2(p)), ...
                        'recovery:preparedTruth','Prepared second moderator and planted truth disagree.');
                end
            end
            expectedX=truth.z;
            if c.ndim==2,expectedX=[truth.z truth.z2 truth.z.*truth.z2];end
            assert(isequal(truth.Xz,expectedX),'recovery:preparedTruth', ...
                'Prepared interaction differs from its moderator product.');
            truth.configuration=c;
            truth.design=PsyRATGammaDynamicTwoFacetRecovery.designTruth(data,c);
            if isfield(c,'retainedCells')
                assert(isequal(truth.design.retainedCells,c.retainedCells), ...
                    'recovery:cellMask','Prepared data do not match the frozen mask.');
            end
            mkdir(destination);
            save(fullfile(destination,'planted.mat'),'c','data','truth');
            writetable(data,fullfile(destination,'data.csv'));
            oldThreads=getenv('STAN_NUM_THREADS'); setenv('STAN_NUM_THREADS','1');
            cleanup=onCleanup(@() setenv('STAN_NUM_THREADS',oldThreads)); %#ok<NASGU>
            rel=psyrat_computevarcomp('data',data,'family','gamma','gammascale',2, ...
                'diffest',2,'diffrescor',1,'dynrel',2,'sserrvar',1+c.subjectLevel, ...
                'engine',1,'withinchain',1,'chains',c.chains,'warmup',c.warmup, ...
                'sampling',c.sampling,'seed',c.seed,'adapt_delta',c.adaptDelta, ...
                'max_treedepth',c.maxTreeDepth,'verbose',c.verbose,'showgui',1, ...
                'priors',struct('gamma',struct('dynamic_trt_tail_scale',c.tailScale)), ...
                'cmdstanoutdir',fullfile(destination,'cmdstan'));
            save(fullfile(destination,'fit.mat'),'rel','truth','-v7.3');
            try
                report=PsyRATGammaDynamicTwoFacetRecovery.audit(rel,truth,destination);
            catch failure
                failureText=getReport(failure,'extended','hyperlinks','off');
                fid=fopen(fullfile(destination,'audit_failure.txt'),'w');
                if fid>=0, fprintf(fid,'%s\n',failureText); fclose(fid); end
                rethrow(failure);
            end
            save(fullfile(destination,'audit.mat'),'report','-v7.3');
            writetable(report.diagnostics,fullfile(destination,'quantity_diagnostics.csv'));
            writetable(report.recovery,fullfile(destination,'component_recovery.csv'));
            writetable(report.display_inventory,fullfile(destination,'display_diagnostic_inventory.csv'));
            writetable(report.extraction,fullfile(destination,'extraction_identity.csv'));
            fid=fopen(fullfile(destination,'model_manifest.json'),'w');
            assert(fid>=0,'recovery:manifest','Cannot write the model manifest.');
            fprintf(fid,'%s\n',jsonencode(report.model)); fclose(fid);
            disp(report.summary);
        end

        function r = components(alpha, sd, cross, logSigma, scaleSD)
            % Independent expansion of products of centered lognormal factors.
            % A nonempty factor subset contributes to the union of its supports.
            % Bit supports: P=1,O=2,T=4,PO=3,PT=5,OT=6; output P,O,T,PO,PT,OT,POT.
            nd=size(alpha,1); support=[1 2 4 3 5 6]; order=[1 2 4 3 5 6 7];
            v=sd.^2; m=exp(alpha+.5*reshape(sum(v,2),nd,2));
            variances=zeros(nd,7,2); covariance=zeros(nd,7);
            q=expm1(v); qc=expm1(cross);
            for mask=1:63
                ix=find(bitget(mask,1:6)); union=0;
                for a=ix, union=bitor(union,support(a)); end
                col=find(order==union);
                for e=1:2
                    variances(:,col,e)=variances(:,col,e)+m(:,e).^2.*prod(q(:,ix,e),2);
                end
                covariance(:,col)=covariance(:,col)+prod(m,2).*prod(qc(:,ix),2);
            end
            observation=exp(2*logSigma+2*scaleSD.^2);
            residual=reshape(variances(:,7,:),nd,2)+observation;
            r=struct('variance',variances,'covariance',covariance, ...
                'observation',observation,'residual',residual);
        end

        function [G,D,relative,absolute] = coefficients(r,counts,no,kind)
            % Exact shared ordinal trial sets, with overlap min(n1,n2).
            % Observation errors independent; POT mean covariance retained.
            nd=size(r.variance,1); v=r.variance;
            v(:,7,:)=reshape(r.residual,nd,1,2);
            a=zeros(nd,7); trialIndexed=[3 5 6 7];
            occasionIndexed=[2 4 6 7];
            for s=1:7
                if ismember(s,trialIndexed)
                    a(:,s)=v(:,s,1)/counts(1)+v(:,s,2)/counts(2) ...
                        -2*r.covariance(:,s)*min(counts)/prod(counts);
                else
                    a(:,s)=v(:,s,1)+v(:,s,2)-2*r.covariance(:,s);
                end
                if ismember(s,occasionIndexed), a(:,s)=a(:,s)/no; end
            end
            switch kind
                case 1, signal=a(:,1)+a(:,4); relative=a(:,5)+a(:,7); extra=a(:,3)+a(:,6);
                case 2, signal=a(:,1)+a(:,5); relative=a(:,4)+a(:,7); extra=a(:,2)+a(:,6);
                case 3, signal=a(:,1); relative=a(:,4)+a(:,5)+a(:,7); extra=a(:,2)+a(:,3)+a(:,6);
                otherwise, error('recovery:kind','Unknown allocation.');
            end
            absolute=relative+extra; G=signal./(signal+relative); D=signal./(signal+absolute);
        end

        function report = extractionIdentity(rel,raw)
            % Public test seam for the complete joint-draw multiset contract.
            report=localExtractionIdentity(rel,raw);
        end

        function [draws,labels,planted] = projectionReference(rel,raw,truth,nocc,summaryInput)
            % Bounded test seam; uses the same independent projection audit
            % as live recovery, without launching Stan or screening tiny fixtures.
            if nargin<5,summaryInput=nocc;end
            fields={'sd_id','sd_occ','sd_trl','sd_oid','sd_tid','sd_to'};
            correlations={'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot'};
            nd=size(raw.b,1);sd=zeros(nd,6,2);cross=zeros(nd,6);
            for k=1:6
                values=raw.(fields{k});sd(:,k,:)=reshape(values(:,1:2),nd,1,2);
                cross(:,k)=raw.(correlations{k}).*values(:,1).*values(:,2);
            end
            [draws,labels,planted]=localProjectionAudit(rel,raw,sd,cross,truth,nocc,summaryInput);
        end

        function [names,draws] = readStanCsv(filename,expectedRows)
            % Strict numeric import; readtable misparses sufficiently wide CSVs.
            % The expected draw count is a protocol input, never inferred away.
            assert(isnumeric(expectedRows)&&isscalar(expectedRows)&&isfinite(expectedRows) ...
                &&expectedRows>=1&&expectedRows==fix(expectedRows),'recovery:csvRows', ...
                'Expected a positive integer draw count.');
            fid=fopen(filename,'r');assert(fid>=0,'recovery:csvOpen','Cannot open chain CSV.');
            cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
            names={};draws=[];nrows=0;lineNumber=0;
            while true
                line=fgetl(fid);if ~ischar(line),break;end
                lineNumber=lineNumber+1;line=strtrim(line);
                if isempty(line)||startsWith(line,'#'),continue;end
                if isempty(names)
                    names=cellfun(@strtrim,strsplit(line,',','CollapseDelimiters',false),'UniformOutput',false);
                    valid=cellfun(@(v)~isempty(regexp(v,'^[A-Za-z][A-Za-z0-9_]*(\.[1-9][0-9]*)*$','once')),names);
                    assert(all(valid)&&numel(unique(names))==numel(names),'recovery:csvHeader', ...
                        'Stan CSV requires unique, nonempty parameter names.');
                    draws=zeros(expectedRows,numel(names));continue;
                end
                assert(sum(line==',')==numel(names)-1,'recovery:csvShape', ...
                    'CSV line %d does not match the %d-column header.',lineNumber,numel(names));
                [row,count,~,next]=sscanf(line,'%f,');
                assert(count==numel(names)&&isempty(strtrim(line(next:end))), ...
                    'recovery:csvNumeric','CSV line %d has a missing or invalid numeric value.',lineNumber);
                assert(all(isfinite(row)),'recovery:csvNonfinite', ...
                    'CSV line %d contains a nonfinite value.',lineNumber);
                nrows=nrows+1;
                assert(nrows<=expectedRows,'recovery:csvRows','More draws than the configured count.');
                draws(nrows,:)=row';
            end
            assert(~isempty(names),'recovery:csvHeader','Stan CSV has no parameter header.');
            assert(nrows==expectedRows,'recovery:csvRows', ...
                'Expected %d draws but read %d.',expectedRows,nrows);
        end

        function kind = precisionType(label)
            % Scientific precision categories, including all subject allocations.
            label=regexprep(label,'^projection[0-9]+_','');
            positive=~isempty(regexp(label, ...
                ['^sd_|_(P|O|T|PO|PT|OT|POT)_event[12]$|' ...
                '_(observation|residual)_event[12]$|_residual_contrast_SD$|_contrast_variance$|^sigma_event[12]_at0$|' ...
                '^P[0-9]+_(observation[12]|residual[12]|SEM_(relative|absolute))(_kind[123])?$'],'once'));
            bounded=~isempty(regexp(label,'_(G|D|ICCg|ICCd)(_kind[123])?$','once'));
            if positive, kind='positive_scale';
            elseif bounded, kind='bounded_coefficient';
            else, kind='signed_or_raw'; end
        end

        function yes = isVarianceMean(label)
            % Variance means only: SD, sigma, SEM, signed covariances and
            % conditional coefficient covariance entries are excluded.
            label=regexprep(label,'^conditional_','');
            label=regexprep(label,'^projection[0-9]+_','');
            yes=~isempty(regexp(label, ...
                ['_(P|O|T|PO|PT|OT|POT)_event[12]$|' ...
                '_(observation|residual)_event[12]$|_contrast_variance$|' ...
                '^P[0-9]+_(observation[12]|residual[12])$'],'once'));
        end

        function cls = policyClass(label)
            % Class of a quantity under section 3.2 of the specification
            % ("Part 2. Precision, by class of quantity", lines 398-426):
            %   'bounded'  G, D and the printed ICCs;
            %   'positive' variance components, relative and absolute SEMs,
            %              the 14 sampled SDs, and any other quantity with
            %              support on the positive half line;
            %   'signed'   correlations, covariances, intercepts, moderator
            %              slopes (Ruling 1 of 2026-11-19).
            % The helper's own label categories (precisionType) map one to
            % one onto these classes, and the same mapping is applied to
            % production rows by psyrat_gamma_difftrt_reported_draws.
            cls=localClassOfType(PsyRATGammaDynamicTwoFacetRecovery.precisionType(label));
        end

        function [diagnostics,recovery] = quantityReports(x,labels,truth,niter,nchains,c,policyForTest)
            % Public test seam for the per-quantity reports. x holds the
            % draws of one quantity per column, chain 1 first, then chain 2,
            % and so on, each chain in iteration order (the order in which
            % localReadChains stacks the chain files). policyForTest is a
            % TEST SEAM only: a struct in the layout of
            % psyrat_gamma_difftrt_policy that replaces the policy, so that a
            % test can show that each criterion of the descriptive policy
            % rows follows the policy's number.
            if nargin<7, policyForTest=[]; end
            [diagnostics,recovery]=localQuantityReports(x,labels,truth,niter,nchains,c,policyForTest);
        end

        function ok = samplingDecision(sampler, gatePassed)
            % THE SAMPLING DECISION of audit (report.sampling_ok). It takes
            % exactly two inputs, the helper's Part 1 record (report.sampler)
            % and the production gate's verdict (report.gate_passed), so the
            % descriptive policy rows of the helper's own targets cannot
            % enter it. Positive form: true only when sampler.passed is a
            % logical scalar true AND gatePassed is a logical scalar true.
            % Anything else (false, NaN, empty, a number, text, a missing
            % field, a non-struct) gives false, so an unavailable input never
            % passes (spec section 3.2, "Unavailable diagnostics fail").
            ok=localIsTrue(gatePassed) && isstruct(sampler) && isscalar(sampler) && ...
                isfield(sampler,'passed') && localIsTrue(sampler.passed);
        end

        function [raw,names,mat,niter,nchains] = readChains(folder,c)
            % Public test seam for the helper's own chain-file reader, so a
            % live test can compare its per-chain arrays with production's
            % stored index (psyrat_gamma_difftrt_chainorder_field).
            [raw,names,mat,niter,nchains]=localReadChains(folder,c);
        end

        function limit = legacyMeanPrecisionLimit(label,c)
            % LEGACY, RECORDED HISTORY ONLY (spec section 3.1, "Further
            % requirements", first bullet). The withdrawn mean-precision limit
            % for positive-scale quantities: 2% of the mean, or 5% for
            % variance means under the stage-5 profile. It feeds only the
            % 'legacy_' columns and decides nothing. Formerly named
            % meanPrecisionLimit; the body is unchanged.
            limit=.02;
            if isfield(c,'varianceMeanPrecision')
                assert(isscalar(c.varianceMeanPrecision)&&isnumeric(c.varianceMeanPrecision)&& ...
                    isfinite(c.varianceMeanPrecision)&&ismember(c.varianceMeanPrecision,[.02 .05]), ...
                    'recovery:precisionProfile','Unknown variance-mean precision profile.');
                if PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(label)
                    limit=c.varianceMeanPrecision;
                end
            end
        end

        function report = audit(rel,truth,destination)
            c=truth.configuration;
            if ~isfield(c,'ndim'), c.ndim=1; end
            report.model=localModelManifest(fullfile(destination,'cmdstan'),c);
            assert(isfield(rel,'sampling_init_radius')&&rel.sampling_init_radius==.1, ...
                'recovery:initialization','Expected the reviewed new-model initialization radius.');
            assert(rel.ndim==c.ndim,'recovery:dimension','Wrong moderator dimension count.');
            report.model.initialization_radius=rel.sampling_init_radius;
            report.model.ndim=c.ndim;
            [raw,names,mat,niter,nchains]=localReadChains(fullfile(destination,'cmdstan'),c);
            report.extraction=PsyRATGammaDynamicTwoFacetRecovery.extractionIdentity(rel,raw);
            writetable(report.extraction,fullfile(destination,'extraction_identity.csv'));
            assert(all(report.extraction.relative_error<1e-10), ...
                'recovery:extraction','Raw CmdStan and REL extraction disagree.');
            report.component_max_relative_error=0;
            targets=[]; labels={}; planted=[];
            fields={'b','b_sigma','b_dim','b_sigma_dim','sd_id','sd_occ','sd_trl','sd_oid','sd_tid','sd_to'};
            trueFields={c.b,c.b_sigma,c.b_dim,c.b_sigma_dim,[c.sd(1,:) c.scaleSD], ...
                c.sd(2,:),c.sd(3,:),c.sd(4,:),c.sd(5,:),c.sd(6,:)};
            for f=1:numel(fields)
                values=raw.(fields{f});
                for k=1:size(values,2)
                    targets(:,end+1)=values(:,k); %#ok<AGROW>
                    labels{end+1}=sprintf('%s_%d',fields{f},k); %#ok<AGROW>
                    planted(end+1)=trueFields{f}(k); %#ok<AGROW>
                end
            end
            for e=1:2
                targets(:,end+1)=exp(raw.b_sigma(:,e)); %#ok<AGROW>
                labels{end+1}=sprintf('sigma_event%d_at0',e); planted(end+1)=exp(c.b_sigma(e)); %#ok<AGROW>
            end
            corFields={'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot'};
            for j=1:6
                targets(:,end+1)=raw.(corFields{j}); labels{end+1}=corFields{j}; planted(end+1)=c.cor(j); %#ok<AGROW>
            end
            for j=1:4
                for k=j+1:4
                    if j==1 && k==2, continue; end
                    targets(:,end+1)=raw.cor_id(:,j,k); %#ok<AGROW>
                    labels{end+1}=sprintf('cor_id_%d_%d',j,k); planted(end+1)=c.cor_id(j,k); %#ok<AGROW>
                end
            end
            sd=cat(2,reshape(raw.sd_id(:,1:2),[],1,2),reshape(raw.sd_occ,[],1,2), ...
                reshape(raw.sd_trl,[],1,2),reshape(raw.sd_oid,[],1,2), ...
                reshape(raw.sd_tid,[],1,2),reshape(raw.sd_to,[],1,2));
            cross=cat(2,raw.cor_p,raw.cor_o,raw.cor_t,raw.cor_po,raw.cor_pt,raw.cor_ot).*sd(:,:,1).*sd(:,:,2);
            supportNames={'P','O','T','PO','PT','OT','POT'};
            grid=[-1;0;1];
            if c.ndim==2, grid=[-1 -1;-1 1;0 0;1 -1;1 1]; end
            for gridIndex=1:size(grid,1)
                z=grid(gridIndex,:); zterms=z; tag=sprintf('z%+g',z(1));
                if c.ndim==2, zterms=[z prod(z)]; tag=sprintf('z1%+g_z2%+g',z); end
                alpha=localPredict(raw.b,raw.b_dim,zterms); ell=localPredict(raw.b_sigma,raw.b_sigma_dim,zterms);
                independent=PsyRATGammaDynamicTwoFacetRecovery.components(alpha,sd,cross,ell,raw.sd_id(:,3:4));
                expected=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(c.b,c.b_dim,zterms),reshape(c.sd,1,6,2), ...
                    c.cor.*c.sd(:,1)'.*c.sd(:,2)',localPredict(c.b_sigma,c.b_sigma_dim,zterms),c.scaleSD);
                err=localCompareProductionComponents(alpha,sd,raw,ell,independent);
                report.component_max_relative_error=max(report.component_max_relative_error,err);
                for j=1:7
                    for e=1:2
                        targets(:,end+1)=independent.variance(:,j,e); %#ok<AGROW>
                        labels{end+1}=sprintf('%s_%s_event%d',tag,supportNames{j},e); %#ok<AGROW>
                        planted(end+1)=expected.variance(1,j,e); %#ok<AGROW>
                    end
                    targets(:,end+1)=independent.covariance(:,j); %#ok<AGROW>
                    labels{end+1}=sprintf('%s_%s_covariance',tag,supportNames{j}); planted(end+1)=expected.covariance(1,j); %#ok<AGROW>
                    targets(:,end+1)=independent.variance(:,j,1)+independent.variance(:,j,2)-2*independent.covariance(:,j); %#ok<AGROW>
                    labels{end+1}=sprintf('%s_%s_contrast_variance',tag,supportNames{j}); %#ok<AGROW>
                    planted(end+1)=expected.variance(1,j,1)+expected.variance(1,j,2)-2*expected.covariance(1,j); %#ok<AGROW>
                end
                for e=1:2
                    for name={'observation','residual'}
                        targets(:,end+1)=independent.(name{1})(:,e); %#ok<AGROW>
                        labels{end+1}=sprintf('%s_%s_event%d',tag,name{1},e); planted(end+1)=expected.(name{1})(1,e); %#ok<AGROW>
                    end
                end
                for kind=1:3
                    [g,d]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(independent,c.ntrl,c.nocc,kind);
                    [gt,dt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(expected,c.ntrl,c.nocc,kind);
                    [ig,id]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(independent,[1 1],1,kind);
                    [igt,idt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(expected,[1 1],1,kind);
                    targets=[targets g d ig id]; labels=[labels {sprintf('%s_G_kind%d',tag,kind),sprintf('%s_D_kind%d',tag,kind), ...
                        sprintf('%s_ICCg_kind%d',tag,kind),sprintf('%s_ICCd_kind%d',tag,kind)}]; planted=[planted gt dt igt idt]; %#ok<AGROW>
                    localCheckSurface(rel,raw,z,c,kind,g,d,'population_marginal',independent);
                end
                targets(:,end+1)=sqrt(sum(independent.residual,2)-2*independent.covariance(:,7)); %#ok<AGROW>
                labels{end+1}=[tag '_residual_contrast_SD']; planted(end+1)=sqrt(sum(expected.residual)-2*expected.covariance(7)); %#ok<AGROW>
                targets=[targets sum(independent.observation,2) sum(independent.residual,2)-2*independent.covariance(:,7)]; %#ok<AGROW>
                labels=[labels {[tag '_observation_contrast_variance'],[tag '_residual_contrast_variance']}]; %#ok<AGROW>
                planted=[planted sum(expected.observation) sum(expected.residual)-2*expected.covariance(7)]; %#ok<AGROW>
                typical=PsyRATGammaDynamicTwoFacetRecovery.components(alpha,sd,cross,ell,zeros(size(ell)));
                typicalTruth=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(c.b,c.b_dim,zterms),reshape(c.sd,1,6,2), ...
                    c.cor.*c.sd(:,1)'.*c.sd(:,2)',localPredict(c.b_sigma,c.b_sigma_dim,zterms),[0 0]);
                for e=1:2
                    targets(:,end+1)=typical.residual(:,e); %#ok<AGROW>
                    labels{end+1}=sprintf('%s_typical_residual_event%d',tag,e); planted(end+1)=typicalTruth.residual(1,e); %#ok<AGROW>
                    targets(:,end+1)=typical.observation(:,e); %#ok<AGROW>
                    labels{end+1}=sprintf('%s_typical_observation_event%d',tag,e); planted(end+1)=typicalTruth.observation(1,e); %#ok<AGROW>
                end
                for kind=1:3
                    [g,d]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(typical,c.ntrl,c.nocc,kind);
                    [gt,dt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(typicalTruth,c.ntrl,c.nocc,kind);
                    [ig,id]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(typical,[1 1],1,kind);
                    [igt,idt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(typicalTruth,[1 1],1,kind);
                    targets=[targets g d ig id]; labels=[labels {sprintf('%s_typical_G_kind%d',tag,kind),sprintf('%s_typical_D_kind%d',tag,kind), ...
                        sprintf('%s_typical_ICCg_kind%d',tag,kind),sprintf('%s_typical_ICCd_kind%d',tag,kind)}]; planted=[planted gt dt igt idt]; %#ok<AGROW>
                    localCheckSurface(rel,raw,z,c,kind,g,d,'typical_person',typical);
                end
                targets(:,end+1)=sqrt(sum(typical.residual,2)-2*typical.covariance(:,7)); %#ok<AGROW>
                labels{end+1}=[tag '_typical_residual_contrast_SD']; planted(end+1)=sqrt(sum(typicalTruth.residual)-2*typicalTruth.covariance(7)); %#ok<AGROW>
                targets=[targets sum(typical.observation,2) sum(typical.residual,2)-2*typical.covariance(:,7)]; %#ok<AGROW>
                labels=[labels {[tag '_typical_observation_contrast_variance'],[tag '_typical_residual_contrast_variance']}]; %#ok<AGROW>
                planted=[planted sum(typicalTruth.observation) sum(typicalTruth.residual)-2*typicalTruth.covariance(7)]; %#ok<AGROW>
            end
            assert(report.component_max_relative_error<1e-9,'recovery:components', ...
                'Independent support-union components disagree with production.');
            if c.subjectLevel
                [personDraws,personLabels,personTruth]=localSubjectAudit(rel,raw,sd,cross,truth);
                targets=[targets personDraws]; labels=[labels personLabels]; planted=[planted personTruth];
            else
                localGroupSummaryAudit(rel,raw,sd,cross,c);
            end
            % Additional count projections keep the original primary labels
            % intact and add only count-dependent quantities. ICCs and raw
            % components already have their unchanged primary diagnostics.
            report.projections=struct('nocc',{},'quantities',{});
            if isfield(c,'projectionOccasions')
                projections=c.projectionOccasions;
                assert(isnumeric(projections)&&isreal(projections)&&isvector(projections)&& ...
                    all(isfinite(projections)&projections>=1&projections==fix(projections))&& ...
                    numel(unique(projections))==numel(projections),'recovery:projection','Invalid occasion projections.');
                for no=projections(:)'
                    [extra,extraLabels,extraTruth]=localProjectionAudit(rel,raw,sd,cross,truth,no);
                    if no==c.nocc
                        report.projections(end+1)=struct('nocc',no,'quantities',0); %#ok<AGROW>
                        continue; % Already monitored under the original labels.
                    end
                    targets=[targets extra];labels=[labels extraLabels];planted=[planted extraTruth]; %#ok<AGROW>
                    report.projections(end+1)=struct('nocc',no,'quantities',numel(extraLabels)); %#ok<AGROW>
                end
                % Default nocc=[] is the existing one-occasion projection;
                % 'observed' refers to global identities, not each person's cells.
                localProjectionAudit(rel,raw,sd,cross,truth,1,[]);
            end
            [report.diagnostics,report.recovery]=localQuantityReports(targets,labels,planted,niter,nchains,c);
            assert(numel(unique(labels))==numel(labels),'recovery:duplicate','Diagnostic targets must not be duplicated.');
            report.display_inventory=localDisplayInventory(c,labels);
            report.inventory_scope=['Every variance-table row at z=0 for both surface targets; ' ...
                'surface residual SD at the predeclared moderator grid; own-person SEM for all ' ...
                'three allocations. This does not claim uniform precision over arbitrary future ' ...
                'viewer grids or count projections. Interval arithmetic is checked. Interval-' ...
                'endpoint Monte Carlo precision is quantified by the indicator effective sample ' ...
                'size at both 95% endpoints of every target (section 3.2, item 3).'];
            div=mat(:,strcmp(names,'divergent__')); depth=mat(:,strcmp(names,'treedepth__'));
            energy=reshape(mat(:,strcmp(names,'energy__')),niter,nchains);
            % LEGACY sampler figures, kept as computed before (report.ebfmi
            % divides by the variance with divisor N, so it is N/(N-1) times
            % the E-BFMI of psyrat_nuts_diag). They are recorded history.
            report.divergences=sum(div); report.depth_saturations=sum(depth>=c.maxTreeDepth);
            report.ebfmi=mean(diff(energy).^2,1)./var(energy,1,1);

            % ---- Decisions under the adopted policy (spec section 3.2) ----
            P=psyrat_gamma_difftrt_policy();
            report.policy=struct('source','psyrat_gamma_difftrt_policy','version',P.version, ...
                'date',P.date,'specification',P.specification);
            % Part 1, sampler diagnostics (section 3.2, lines 382-388): no
            % divergent transition, no iteration at the maximum tree depth,
            % E-BFMI of at least the minimum in EVERY chain, computed within
            % each chain. psyrat_nuts_diag is production's implementation.
            % Each rule is written in the positive form: a NaN (an
            % unavailable diagnostic) makes the comparison false, so it can
            % never pass. This is the helper's own reading from the
            % CONFIGURED limit c.maxTreeDepth, not the gate's Part 1 (which
            % also checks the recorded limit and CmdStan's echo of it);
            % sampling_ok also requires the gate.
            nuts=psyrat_nuts_diag(energy,reshape(depth,niter,nchains), ...
                reshape(div,niter,nchains),c.maxTreeDepth);
            report.sampler=struct('nuts',nuts,'available',isequal(nuts.available,true), ...
                'n_divergent_total',nuts.n_divergent_total, ...
                'n_max_depth_total',nuts.n_max_depth_total, ...
                'ebfmi',nuts.ebfmi,'ebfmi_min',nuts.ebfmi_min, ...
                'c_divergent',localOutcome(isfinite(nuts.n_divergent_total), ...
                    nuts.n_divergent_total<=P.gate.divergent_max), ...
                'c_treedepth',localOutcome(isfinite(nuts.n_max_depth_total), ...
                    nuts.n_max_depth_total<=P.gate.treedepth_saturated_max), ...
                'c_ebfmi',localOutcome(isfinite(nuts.ebfmi_min), ...
                    nuts.ebfmi_min>=P.gate.ebfmi_min));
            report.sampler.passed=report.sampler.available && ...
                all(strcmp({report.sampler.c_divergent,report.sampler.c_treedepth, ...
                report.sampler.c_ebfmi},'passed'));
            % DESCRIPTION ONLY: whether every policy row of the helper's own
            % targets passes (localQuantityReports, column policy_row_ok). The
            % helper's target list is wider than the gated set of section
            % 3.2, and the endpoint rule is applied to every target, so this
            % flag describes the helper's targets and decides nothing.
            report.policy_rows_all_ok=all(report.diagnostics.policy_row_ok);
            % The production gate on the fitted result (section 3.2, "Gated
            % set"), at the policy's default selection. It is the only judge
            % of the precision of reported quantities. The gate of analysis
            % 16 contains that of analysis 15.
            [report.gate,~]=psyrat_gamma_difftrt_gate(rel,[]);
            report.gate_analysis='analysis15';
            if c.subjectLevel, report.gate_analysis='analysis16'; end
            verdict=report.gate.(report.gate_analysis);
            report.gate_passed=isequal(verdict.applicable,true)&&isequal(verdict.passed,true);
            % sampling_ok FOLLOWS THE ADOPTED POLICY (meaning changed in Unit 7;
            % the earlier meaning is kept as legacy_sampling_ok below). It is
            % the helper's Part 1 reading and the production gate, and
            % nothing else: samplingDecision takes only those two inputs, so
            % the descriptive policy rows cannot enter it.
            report.sampling_ok=PsyRATGammaDynamicTwoFacetRecovery.samplingDecision(report.sampler,report.gate_passed);
            % Recovery: the standardized error is centered on the posterior
            % MEAN (spec section 3.1, first bullet; harness item 7). The
            % four-SD tolerance is this helper's own recovery criterion, not
            % a policy threshold, and is unchanged.
            % Every component's coverage and standardized discrepancy are retained.
            % A single dataset cannot establish repeated-sampling calibration.
            report.recovery_ok=all(abs(report.recovery.standardized_error_mean)<4);
            report.accepted=report.sampling_ok && report.recovery_ok && ~strcmp(c.regime,'pilot');

            % ---- LEGACY decisions, RECORDED HISTORY ONLY -------------------
            % Exactly the formulas used before Unit 7, on the unchanged legacy
            % columns. They decide nothing and are kept so that a new report
            % can be set beside a stored one. Former names: sampling_ok,
            % sampling_ok_original_2pct, recovery_ok, accepted.
            report.legacy_sampling_ok=all(report.diagnostics.rhat<1.01 & report.diagnostics.ess_bulk>=400 ...
                & report.diagnostics.ess_tail>=400 & report.diagnostics.mcse_sd_ratio<.05 ...
                & report.diagnostics.legacy_point_precision_ok) ...
                && report.divergences==0 && report.depth_saturations==0 && all(report.ebfmi>.3);
            report.legacy_sampling_ok_rule2pct=all(report.diagnostics.rhat<1.01 & report.diagnostics.ess_bulk>=400 ...
                & report.diagnostics.ess_tail>=400 & report.diagnostics.mcse_sd_ratio<.05 ...
                & report.diagnostics.legacy_rule2pct_ok) ...
                && report.divergences==0 && report.depth_saturations==0 && all(report.ebfmi>.3);
            report.legacy_recovery_ok=all(abs(report.recovery.legacy_standardized_error_median)<4);
            report.legacy_accepted=report.legacy_sampling_ok && report.legacy_recovery_ok && ~strcmp(c.regime,'pilot');
            report.scope=['Bounded extraction, numerical precision and planted-truth recovery. ' ...
                'This gate alone does not establish prior robustness, repeated-sampling calibration, ' ...
                'or existence of posterior moments. The exact saved model and its prior-moment ' ...
                'derivation must be reviewed separately.'];
            report.summary=struct('regime',c.regime,'subjectLevel',c.subjectLevel, ...
                'quantities',height(report.diagnostics),'sampling_ok',report.sampling_ok, ...
                'recovery_ok',report.recovery_ok,'accepted',report.accepted, ...
                'max_rhat',max(report.diagnostics.rhat),'min_ess',min([report.diagnostics.ess_bulk;report.diagnostics.ess_tail]), ...
                'divergences',report.divergences,'max_component_error',report.component_max_relative_error);
            % Policy figures. 'includenan' keeps an unavailable value visible
            % instead of letting max/min skip it.
            report.summary.sampler_ok=report.sampler.passed;
            report.summary.gate_passed=report.gate_passed;
            % Descriptive: helper targets whose policy row fails (decides nothing).
            report.summary.policy_row_failures=sum(~report.diagnostics.policy_row_ok);
            report.summary.policy_max_rhat=max(report.diagnostics.policy_rhat,[],'includenan');
            report.summary.policy_min_ess=min([report.diagnostics.policy_ess_bulk; ...
                report.diagnostics.policy_ess_tail],[],'includenan');
            report.summary.max_abs_standardized_error_mean=max(abs(report.recovery.standardized_error_mean),[],'includenan');
            % LEGACY figures, recorded history only. Former names:
            % point_precision_failures, sampling_ok_original_2pct,
            % point_precision_failures_original_2pct.
            report.summary.legacy_sampling_ok=report.legacy_sampling_ok;
            report.summary.legacy_recovery_ok=report.legacy_recovery_ok;
            report.summary.legacy_accepted=report.legacy_accepted;
            report.summary.legacy_point_precision_failures=sum(~report.diagnostics.legacy_point_precision_ok);
            report.summary.legacy_sampling_ok_rule2pct=report.legacy_sampling_ok_rule2pct;
            report.summary.legacy_rule2pct_failures=sum(~report.diagnostics.legacy_rule2pct_ok);
        end
    end
end

function metadata=localModelManifest(folder,c)
models=dir(fullfile(folder,'*.stan'));
assert(numel(models)==1,'recovery:model','Expected exactly one emitted model.');
filename=fullfile(models(1).folder,models(1).name);
fid=fopen(filename,'r'); assert(fid>=0); cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8'); digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8'));
hash=lower(sprintf('%02x',typecast(digest.digest(),'uint8')));
source=char(bytes'); blocks={'id','trl','occ','tid','oid','to'};
assert(isfield(c,'tailScale'),'recovery:prior','Obsolete model lacks the finite-moment prior configuration.');
for k=1:numel(blocks)
    expected=sprintf('target += -dot_self(square(sd_%s / %.17g));',blocks{k},c.tailScale);
    assert(contains(source,expected),'recovery:prior','Missing or wrong quartic prior for %s.',blocks{k});
end
% The occasion SDs have a half-normal core since 2026-11-16; record what the
% emitted program actually contains, not a fixed description.
family='half Student-t core times exp(-(SD/c)^4)';
if contains(source,'sd_occ ~ normal(')
    family=[family '; occasion SDs: half-normal core times exp(-(SD/c)^4)'];
end
metadata=struct('source',filename,'sha256',hash,'bytes',numel(bytes), ...
    'dynamic_trt_tail_scale',c.tailScale,'prior_family',family);
end

function value=localPredict(intercept,slopes,zterms)
k=numel(zterms); zterms=zterms(:);
assert(size(slopes,2)==2*k,'recovery:slopes','Interleaved slope block has wrong width.');
value=intercept+[slopes(:,1:2:end)*zterms slopes(:,2:2:end)*zterms];
end

function [raw,names,mat,niter,nchains]=localReadChains(folder,c)
files=dir(fullfile(folder,'**','output-*.csv'));
assert(numel(files)==c.chains,'recovery:chains','Expected exactly the configured chain CSVs.');
mat=[]; names={}; niter=0;
for k=1:numel(files)
    filename=fullfile(files(k).folder,files(k).name);
    fid=fopen(filename,'r'); assert(fid>=0); prefix=fread(fid,8192,'*char')'; fclose(fid);
    initial=regexp(prefix,'(?m)^# init = ([^\r\n]+)','tokens','once');
    assert(~isempty(initial)&&str2double(initial{1})==.1, ...
        'recovery:initialization','Saved chain used an unexpected initialization radius.');
    [chainNames,chainDraws]=PsyRATGammaDynamicTwoFacetRecovery.readStanCsv(filename,c.sampling);
    if k==1, names=chainNames; niter=size(chainDraws,1);
    else, assert(isequal(names,chainNames)&&size(chainDraws,1)==niter); end
    mat=[mat;chainDraws]; %#ok<AGROW>
end
assert(niter==c.sampling,'recovery:draws','Unexpected sampling count or retained warmup.');
nchains=numel(files); raw=struct();
vectorFields={'b','b_sigma','b_dim','b_sigma_dim','sd_id','sd_trl','sd_occ','sd_tid','sd_oid','sd_to'};
for k=1:numel(vectorFields)
    f=vectorFields{k}; n=2; if strcmp(f,'sd_id'), n=4; end
    if any(strcmp(f,{'b_dim','b_sigma_dim'})) && c.ndim==2, n=6; end
    x=zeros(size(mat,1),n);
    for j=1:n, x(:,j)=localColumn(names,mat,sprintf('%s.%d',f,j)); end
    raw.(f)=x;
end
for f={'cor_p','cor_t','cor_o','cor_pt','cor_po','cor_ot'}
    raw.(f{1})=localColumn(names,mat,f{1});
end
raw.cor_id=zeros(size(mat,1),4,4);
raw.L_id=zeros(size(mat,1),4,4);
for j=1:4, for k=1:4
    raw.cor_id(:,j,k)=localColumn(names,mat,sprintf('cor_id.%d.%d',j,k));
    raw.L_id(:,j,k)=localColumn(names,mat,sprintf('L_id.%d.%d',j,k));
end, end
raw.r_id=zeros(size(mat,1),c.nsub,4);
for j=1:c.nsub, for k=1:4
    raw.r_id(:,j,k)=localColumn(names,mat,sprintf('r_id.%d.%d',j,k));
end, end
end

function x=localColumn(names,mat,name)
ix=find(strcmp(names,name)); assert(isscalar(ix),'recovery:column','Missing or repeated raw column %s.',name);
x=mat(:,ix);
end

function t=localExtractionIdentity(rel,raw)
fields=fieldnames(raw); errors=zeros(numel(fields),1); rawKey=[]; relKey=[];
% Compare complete draw rows as multisets: rounded single-parameter collisions
% and legitimate repeated MCMC states cannot invalidate extraction identity.
% Keeping every coordinate together also catches incorrect joint permutations.
for k=1:numel(fields)
    a=raw.(fields{k}); b=localRelDraws(rel,fields{k});
    assert(isequal(size(a),size(b)),'recovery:shape','Wrong extracted shape for %s.',fields{k});
    rawKey=[rawKey reshape(a,size(a,1),[])]; %#ok<AGROW>
    relKey=[relKey reshape(b,size(b,1),[])]; %#ok<AGROW>
end
[~,orderRaw]=sortrows(rawKey); [~,orderRel]=sortrows(relKey);
for k=1:numel(fields)
    f=fields{k}; a=raw.(f); b=localRelDraws(rel,f);
    assert(isequal(size(a),size(b)),'recovery:shape','Wrong extracted shape for %s.',f);
    a=a(orderRaw,:,:); b=b(orderRel,:,:);
    errors(k)=max(abs(a(:)-b(:))./max(1,abs(a(:))));
end
if isfield(rel.out,'er_var_ss1')
    for e=1:2
        a=raw.b_sigma(:,e)+raw.r_id(:,:,e+2);
        f=sprintf('er_var_ss%d',e); b=localRelDraws(rel,f);
        assert(isequal(size(a),size(b)),'recovery:shape','Wrong subject residual encoding shape.');
        a=a(orderRaw,:); b=b(orderRel,:);
        fields{end+1}=f; errors(end+1)=max(abs(a(:)-b(:))./max(1,abs(a(:)))); %#ok<AGROW>
    end
end
t=table(fields,errors,'VariableNames',{'parameter','relative_error'});
end

function x=localRelDraws(rel,f)
if strcmp(f,'cor_p') && ~isfield(rel.out,f)
    x=localRelDraws(rel,'cor_id'); x=x(:,1,2); return;
end
assert(isfield(rel.out,f),'recovery:carrier','Missing REL.out.%s.',f);
x=rel.out.(f); if iscell(x), x=x{1}; end
if iscell(x), x=cell2mat(x); end
end

function err=localCompareProductionComponents(alpha,sd,raw,ell,ref)
names={'sigma_p2','sigma_o2','sigma_t2','sigma_po2','sigma_pt2','sigma_ot2'};
err=0;
for e=1:2
    v=psyrat_gamma_varcomps_trt_ls_stable(alpha(:,e),sd(:,1,e),sd(:,2,e),sd(:,3,e), ...
        sd(:,4,e),sd(:,5,e),sd(:,6,e),ell(:,e),raw.sd_id(:,e+2));
    for k=1:6, err=max(err,localError(v.(names{k}),ref.variance(:,k,e))); end
    err=max(err,localError(v.sigma_res2,ref.residual(:,e)));
    err=max(err,localError(v.e_cond_var,ref.observation(:,e)));
    remainder=psyrat_gamma_mean_remainder_trt(alpha(:,e),sd(:,1,e),sd(:,2,e),sd(:,3,e), ...
        sd(:,4,e),sd(:,5,e),sd(:,6,e));
    err=max(err,localError(remainder,ref.variance(:,7,e)));
end
cc=psyrat_gamma_crosscov_trt_stable(alpha(:,1),sd(:,1,1),sd(:,2,1),sd(:,3,1),sd(:,4,1),sd(:,5,1),sd(:,6,1), ...
    alpha(:,2),sd(:,1,2),sd(:,2,2),sd(:,3,2),sd(:,4,2),sd(:,5,2),sd(:,6,2), ...
    raw.cor_p,raw.cor_o,raw.cor_t,raw.cor_po,raw.cor_pt,raw.cor_ot);
names={'cov_p','cov_o','cov_t','cov_po','cov_pt','cov_ot','cov_res'};
for k=1:7, err=max(err,localError(cc.(names{k}),ref.covariance(:,k))); end
end

function e=localError(a,b)
assert(all(isfinite(a(:)))&&all(isfinite(b(:))),'recovery:nonfinite','Nonfinite component.');
e=max(abs(a(:)-b(:))./max(1,abs(b(:))));
end

function localCheckSurface(~,raw,z,c,kind,g,d,target,reference)
args={}; fields=setdiff(fieldnames(raw),{'r_id','L_id','cor_p'});
for k=1:numel(fields), args=[args {fields{k},raw.(fields{k})}]; end %#ok<AGROW>
if c.ndim==2, args=[args {'z2',z(2)}]; end
out=psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:},'ndim',c.ndim,'z1',z(1), ...
    'obs',c.ntrl,'nocc',c.nocc,'reltype',kind,'CI',.95,'surface_target',target);
assert(localError(out.G.pt,mean(g))<1e-9 && localError(out.D.pt,mean(d))<1e-9, ...
    'recovery:surface','Surface disagrees with independent exact-overlap coefficient.');
qg=quantile(g,[.025 .975]); qd=quantile(d,[.025 .975]);
assert(localError([out.G.ll out.G.ul],qg)<1e-9 && localError([out.D.ll out.D.ul],qd)<1e-9, ...
    'recovery:surface','Surface interval differs from the independent coefficient draws.');
[ig,id]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(reference,[1 1],1,kind);
assert(localError([out.ICCg.pt out.ICCg.ll out.ICCg.ul],[mean(ig) quantile(ig,[.025 .975])])<1e-9 ...
    && localError([out.ICCd.pt out.ICCd.ll out.ICCd.ul],[mean(id) quantile(id,[.025 .975])])<1e-9, ...
    'recovery:surface','ICC differs from the independent single-observation coefficient.');
sd=sqrt(sum(reference.residual,2)-2*reference.covariance(:,7));
assert(localError(out.sige_pt,mean(sd))<1e-9,'recovery:surface','Residual contrast SD is incorrect.');
end

function localGroupSummaryAudit(rel,raw,sd,cross,c)
if isfield(c,'cellTrialCounts')
    actual=PsyRATGammaDynamicTwoFacetRecovery.cellTrialCounts(c);
    stored=reshape(median(reshape(actual,[],2),1),1,2);
    assert(isequal(rel.out.ntrials_ev(:)',stored),'recovery:counts', ...
        'Stored default group counts differ from independent raw-cell medians.');
    localGroupSummaryAtCounts(rel,raw,sd,cross,c,max(1,round(stored)),{});
    localGroupSummaryAtCounts(rel,raw,sd,cross,c,c.ntrl,{'obs',c.ntrl});
else
    localGroupSummaryAtCounts(rel,raw,sd,cross,c,c.ntrl,{});
end
end

function localGroupSummaryAtCounts(rel,raw,sd,cross,c,counts,extra)
summary=psyrat_dynrel_summary(rel,'CI',.95,'nocc','observed','ngrid',3, ...
    'reltype',3,'surface_target','population_marginal',extra{:});
st=summary.strata(1);
localVarianceTableAudit(st.varcomp,raw,sd,cross,'population_marginal');
assert(isequal(st.obs_ev(:)',counts)&&st.nocc==c.nocc, ...
    'recovery:counts','Summary lost per-event trial counts or observed occasions.');
for a=1:numel(st.z1)
    z2=0; if c.ndim==2, z2=st.z2; end
    for b=1:numel(z2)
        zterms=st.z1(a); if c.ndim==2, zterms=[st.z1(a) z2(b) st.z1(a)*z2(b)]; end
        r=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(raw.b,raw.b_dim,zterms), ...
            sd,cross,localPredict(raw.b_sigma,raw.b_sigma_dim,zterms),raw.sd_id(:,3:4));
        [g,d]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,counts,c.nocc,3);
        if c.ndim==1, index=a; else, index=sub2ind(size(st.G.pt),a,b); end
        assert(localError([st.G.pt(index) st.G.ll(index) st.G.ul(index)],[mean(g) quantile(g,[.025 .975])])<1e-9 ...
            && localError([st.D.pt(index) st.D.ll(index) st.D.ul(index)],[mean(d) quantile(d,[.025 .975])])<1e-9, ...
            'recovery:summary','End-to-end group summary differs from independent reference.');
        [ig,id]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,[1 1],1,3);
        assert(localError([st.ICCg.pt(index) st.ICCg.ll(index) st.ICCg.ul(index)],[mean(ig) quantile(ig,[.025 .975])])<1e-9 ...
            && localError([st.ICCd.pt(index) st.ICCd.ll(index) st.ICCd.ul(index)],[mean(id) quantile(id,[.025 .975])])<1e-9 ...
            && localError(st.sige_pt(index),mean(sqrt(sum(r.residual,2)-2*r.covariance(:,7))))<1e-9, ...
            'recovery:summary','End-to-end group ICC/residual SD summary is incorrect.');
    end
end
typicalSummary=psyrat_dynrel_summary(rel,'CI',.95,'nocc','observed','ngrid',3, ...
    'reltype',3,'surface_target','typical_person',extra{:});
assert(isequal(typicalSummary.strata(1).obs_ev(:)',counts), ...
    'recovery:counts','Typical-person summary changed the requested counts.');
localVarianceTableAudit(typicalSummary.strata(1).varcomp,raw,sd,cross,'typical_person');
end

function [draws,labels,planted]=localProjectionAudit(rel,raw,sd,cross,truth,nocc,summaryInput)
c=truth.configuration; projected=c; projected.nocc=nocc;
if nargin<7, summaryInput=nocc; end
prefix=sprintf('projection%d_',nocc);
draws=[];labels={};planted=[];
grid=[-1;0;1]; if c.ndim==2,grid=[-1 -1;-1 1;0 0;1 -1;1 1];end
for surface={'population_marginal','typical_person'}
    scale=raw.sd_id(:,3:4); trueScale=c.scaleSD; suffix='';
    if strcmp(surface{1},'typical_person')
        scale=zeros(size(scale));trueScale=[0 0];suffix='_typical';
    end
    for j=1:size(grid,1)
        z=grid(j,:);terms=z;tag=sprintf('z%+g',z);
        if c.ndim==2,terms=[z prod(z)];tag=sprintf('z1%+g_z2%+g',z);end
        r=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(raw.b,raw.b_dim,terms), ...
            sd,cross,localPredict(raw.b_sigma,raw.b_sigma_dim,terms),scale);
        t=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(c.b,c.b_dim,terms), ...
            reshape(c.sd,1,6,2),c.cor.*c.sd(:,1)'.*c.sd(:,2)', ...
            localPredict(c.b_sigma,c.b_sigma_dim,terms),trueScale);
        for kind=1:3
            [g,d]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,c.ntrl,nocc,kind);
            [gt,dt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(t,c.ntrl,nocc,kind);
            localCheckSurface(rel,raw,z,projected,kind,g,d,surface{1},r);
            draws=[draws g d];planted=[planted gt dt]; %#ok<AGROW>
            labels=[labels {sprintf('%s%s%s_G_kind%d',prefix,tag,suffix,kind), ...
                sprintf('%s%s%s_D_kind%d',prefix,tag,suffix,kind)}]; %#ok<AGROW>
        end
    end
    % Also verify every summary-grid point, the count metadata and displayed
    % intervals under each surface/allocation, independent of the fixed grid.
    for kind=1:3
        summary=psyrat_dynrel_summary(rel,'CI',.95,'nocc',summaryInput,'ngrid',3, ...
            'reltype',kind,'surface_target',surface{1});st=summary.strata(1);
        assert(st.nocc==nocc&&isequal(st.obs_ev(:)',c.ntrl), ...
            'recovery:projection','Summary changed the declared projection counts.');
        localVarianceTableAudit(st.varcomp,raw,sd,cross,surface{1});
        axis2=0;if c.ndim==2,axis2=st.z2;end
        for a=1:numel(st.z1)
            for b=1:numel(axis2)
                terms=st.z1(a);index=a;
                if c.ndim==2
                    terms=[terms axis2(b) terms*axis2(b)];index=sub2ind(size(st.G.pt),a,b);
                end
                r=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(raw.b,raw.b_dim,terms), ...
                    sd,cross,localPredict(raw.b_sigma,raw.b_sigma_dim,terms),scale);
                [g,d]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,c.ntrl,nocc,kind);
                [ig,id]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,[1 1],1,kind);
                fields={'G','D','ICCg','ICCd'};values={g,d,ig,id};
                for k=1:4
                    got=st.(fields{k}); want=values{k};
                    assert(localError([got.pt(index) got.ll(index) got.ul(index)], ...
                        [mean(want) quantile(want,[.025 .975])])<1e-9, ...
                        'recovery:projection','Projected summary differs from the independent reference.');
                end
            end
        end
    end
end
if c.subjectLevel
    [own,ownLabels,ownTruth]=localSubjectAudit(rel,raw,sd,cross,truth,nocc,summaryInput);
    selected=~cellfun(@isempty,regexp(ownLabels,'_(G|D|SEM_relative|SEM_absolute)(_kind[123])?$','once'));
    draws=[draws own(:,selected)];planted=[planted ownTruth(selected)];
    labels=[labels cellfun(@(s)[prefix s],ownLabels(selected),'UniformOutput',false)];
end
end

function [draws,labels,planted]=localSubjectAudit(rel,raw,sd,cross,truth,nocc,summaryInput)
c=truth.configuration; people=rel.out.ssinfo{1};
if nargin<6, nocc=c.nocc; end
if nargin<7, summaryInput='observed'; end
if isfield(c,'cellTrialCounts')
    localGroupSummaryAudit(rel,raw,sd,cross,c);
end
assert(height(people)==c.nsub&&isequal(sort(people.id2),(1:c.nsub)'), ...
    'recovery:identity','Participant identities are not a permutation.');
for p=1:height(people)
    id=people.id2(p);
    assert(strcmp(people.id{p},sprintf('P%03d',id))&&abs(people.z1(p)-truth.z(id))<1e-10, ...
        'recovery:identity','Participant label or standardized dimension was misaligned.');
    if c.ndim==2
        assert(abs(people.z2(p)-truth.z2(id))<1e-10,'recovery:identity','Second moderator is misaligned.');
    end
    if isfield(truth,'design')
        assert(isequal([people.trls1(p) people.trls2(p)],truth.design.personTrialsPerCell(id,:))&& ...
            isequal([people.occs1(p) people.occs2(p)],truth.design.personOccasions(id,:)), ...
            'recovery:counts','Participant observed counts disagree with raw-cell truth.');
    end
end
args={}; fields=setdiff(fieldnames(raw),{'r_id','L_id','cor_p'});
for k=1:numel(fields), args=[args {fields{k},raw.(fields{k})}]; end %#ok<AGROW>
gen=cell(1,3);dep=gen;
for kind=1:3
    [gen{kind},dep{kind}]=psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:},'ndim',c.ndim,'idtable',people, ...
        'er_ss1',raw.b_sigma(:,1)+raw.r_id(:,:,3),'er_ss2',raw.b_sigma(:,2)+raw.r_id(:,:,4), ...
        'nocc',nocc,'reltype',kind,'CI',.95);
end
draws=[]; labels={}; planted=[];
for p=1:height(people)
    id=people.id2(p); zterms=truth.Xz(id,:);
    ownScale=localPredict(raw.b_sigma,raw.b_sigma_dim,zterms)+reshape(raw.r_id(:,id,3:4),[],2);
    r=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(raw.b,raw.b_dim,zterms),sd,cross,ownScale,zeros(size(ownScale)));
    t=PsyRATGammaDynamicTwoFacetRecovery.components(localPredict(c.b,c.b_dim,zterms),reshape(c.sd,1,6,2), ...
        c.cor.*c.sd(:,1)'.*c.sd(:,2)',localPredict(c.b_sigma,c.b_sigma_dim,zterms)+truth.personEffects(id,3:4),[0 0]);
    % Shared observation and pooled residual targets occur once per person.
    draws=[draws r.observation r.residual];planted=[planted t.observation t.residual]; %#ok<AGROW>
    for suffix={'observation1','observation2','residual1','residual2'}
        labels{end+1}=sprintf('P%03d_%s',id,suffix{1}); %#ok<AGROW>
    end
    % Preserve CES (kind3) labels; append the two additional allocations.
    for kind=[3 1 2]
        gtab=gen{kind};dtab=dep{kind};ending='';
        if kind~=3,ending=sprintf('_kind%d',kind);end
        counts=[people.trls1(p) people.trls2(p)];
        [g,d,relative,absolute]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,counts,nocc,kind);
        [gt,dt,relativeTruth,absoluteTruth]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(t,counts,nocc,kind);
        [ig,idraw]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(r,[1 1],1,kind);
        [igt,idt]=PsyRATGammaDynamicTwoFacetRecovery.coefficients(t,[1 1],1,kind);
        assert(localError([gtab.rel_pt(p) gtab.rel_ll(p) gtab.rel_ul(p)],[mean(g) quantile(g,[.025 .975])])<1e-9 ...
            && localError([dtab.rel_pt(p) dtab.rel_ll(p) dtab.rel_ul(p)],[mean(d) quantile(d,[.025 .975])])<1e-9, ...
            'recovery:subject','Subject coefficient/interval differs for kind %d, person %d.',kind,id);
        assert(localError([gtab.sem_pt(p) gtab.sem_ll(p) gtab.sem_ul(p)],[mean(sqrt(relative)) quantile(sqrt(relative),[.025 .975])])<1e-9 ...
            && localError([dtab.sem_pt(p) dtab.sem_ll(p) dtab.sem_ul(p)],[mean(sqrt(absolute)) quantile(sqrt(absolute),[.025 .975])])<1e-9, ...
            'recovery:subject','Subject SEM/interval differs for kind %d, person %d.',kind,id);
        assert(localError([gtab.icc_pt(p) gtab.icc_ll(p) gtab.icc_ul(p)],[mean(ig) quantile(ig,[.025 .975])])<1e-9 ...
            && localError([dtab.icc_pt(p) dtab.icc_ll(p) dtab.icc_ul(p)],[mean(idraw) quantile(idraw,[.025 .975])])<1e-9, ...
            'recovery:subject','Subject ICC/interval differs for kind %d, person %d.',kind,id);
        draws=[draws g d sqrt(relative) sqrt(absolute) ig idraw]; %#ok<AGROW>
        for suffix={'G','D','SEM_relative','SEM_absolute','ICCg','ICCd'}
            labels{end+1}=sprintf('P%03d_%s%s',id,suffix{1},ending); %#ok<AGROW>
        end
        planted=[planted gt dt sqrt(relativeTruth) sqrt(absoluteTruth) igt idt]; %#ok<AGROW>
    end
end
% Exercise all three actual summary consumers, including every displayed limit.
for kind=1:3
    summary=psyrat_dynrel_summary(rel,'CI',.95,'nocc',summaryInput,'ngrid',3,'reltype',kind);
    tableOut=summary.strata(1).ssrel_table;gtab=gen{kind};dtab=dep{kind};
    localVarianceTableAudit(summary.strata(1).varcomp,raw,sd,cross,summary.surface_target);
    assert(isequal(tableOut.id2,gtab.id2),'recovery:summary','Summary participant order changed.');
    assert(summary.strata(1).nocc==nocc&&all(tableOut.nocc_projection==nocc), ...
        'recovery:projection','Summary lost the selected D-study occasion projection.');
    for edge={'pt','ll','ul'}
        e=edge{1};
        assert(localError(tableOut.(['gen_' e]),gtab.(['rel_' e]))<1e-9 ...
            && localError(tableOut.(['dep_' e]),dtab.(['rel_' e]))<1e-9 ...
            && localError(tableOut.(['iccg_' e]),gtab.(['icc_' e]))<1e-9 ...
            && localError(tableOut.(['iccd_' e]),dtab.(['icc_' e]))<1e-9 ...
            && localError(tableOut.(['sem_gen_' e]),gtab.(['sem_' e]))<1e-9 ...
            && localError(tableOut.(['sem_dep_' e]),dtab.(['sem_' e]))<1e-9, ...
            'recovery:summary','Subject summary packing differs for kind %d, edge %s.',kind,e);
    end
end
typicalSummary=psyrat_dynrel_summary(rel,'CI',.95,'nocc',summaryInput,'ngrid',3, ...
    'reltype',3,'surface_target','typical_person');
localVarianceTableAudit(typicalSummary.strata(1).varcomp,raw,sd,cross,'typical_person');
end

function localVarianceTableAudit(t,raw,sd,cross,target)
scale=raw.sd_id(:,3:4);
if strcmp(target,'typical_person'), scale=zeros(size(scale));
else, assert(strcmp(target,'population_marginal'),'recovery:target','Unknown table target.'); end
r=PsyRATGammaDynamicTwoFacetRecovery.components(raw.b,sd,cross,raw.b_sigma,scale);
symbols={'p','o','i','po','pt','io'};
for k=1:6
    for e=1:2
        localTableRow(t,sprintf('sigma^2_%s,%d(0)',symbols{k},e),r.variance(:,k,e));
    end
    localTableRow(t,sprintf('sigma_%s,12(0)',symbols{k}),r.covariance(:,k));
    localTableRow(t,sprintf('sigma^2_%s_delta(0)',symbols{k}), ...
        r.variance(:,k,1)+r.variance(:,k,2)-2*r.covariance(:,k));
end
for e=1:2
    localTableRow(t,sprintf('R_%d(0)',e),r.variance(:,7,e));
    localTableRow(t,sprintf('Q_%d(0)',e),r.observation(:,e));
    localTableRow(t,sprintf('sigma^2_pto,e,%d(0)',e),r.residual(:,e));
    localTableRow(t,sprintf('alpha_%d(0)',e),raw.b(:,e));
    localTableRow(t,sprintf('logsigma_%d(0)',e),raw.b_sigma(:,e));
    localTableRow(t,sprintf('sigma_%d(0)',e),exp(raw.b_sigma(:,e)));
    localTableRow(t,sprintf('s_p,%d',e),raw.sd_id(:,e));
    localTableRow(t,sprintf('s_sigma,%d',e),raw.sd_id(:,e+2));
    localTableRow(t,sprintf('rho_ps,%d',e),raw.cor_id(:,e,e+2));
end
localTableRow(t,'rho_p',raw.cor_p);
localTableRow(t,'sigma_pto,12(0)',r.covariance(:,7));
localTableRow(t,'sigma^2_pto,e_delta(0)',sum(r.residual,2)-2*r.covariance(:,7));
for k=2:6
    for e=1:2, localTableRow(t,sprintf('s_%s,%d',symbols{k},e),sd(:,k,e)); end
    correlations=cat(2,raw.cor_p,raw.cor_o,raw.cor_t,raw.cor_po,raw.cor_pt,raw.cor_ot);
    localTableRow(t,sprintf('rho_%s',symbols{k}),correlations(:,k));
end
for k=1:size(raw.b_dim,2)/2
    for e=1:2
        localTableRow(t,sprintf('b_dim,%d_%d',e,k),raw.b_dim(:,2*(k-1)+e));
        localTableRow(t,sprintf('b_sigma_dim,%d_%d',e,k),raw.b_sigma_dim(:,2*(k-1)+e));
    end
end
hasScaleCorrelation=any(strcmp(t.symbol,'rho_sigma1,sigma2'));
if hasScaleCorrelation
    localTableRow(t,'rho_sigma1,sigma2',raw.cor_id(:,3,4));
end
ndim=1;if size(raw.b_dim,2)==6,ndim=2;end
mapping=localVarianceDisplayMap(ndim,hasScaleCorrelation,target);
assert(isequal(sort(t.symbol(:)),sort(mapping.symbol(:))), ...
    'recovery:inventory','Displayed variance table contains an unmapped or missing row.');
end

function mapping=localVarianceDisplayMap(ndim,subject,target)
zero='z+0';terms=1;
if ndim==2,zero='z1+0_z2+0';terms=3;end
selected=zero;if strcmp(target,'typical_person'),selected=[zero '_typical'];end
symbols={};quantities={};support={'P','O','T','PO','PT','OT'};short={'p','o','i','po','pt','io'};
sdNames={'sd_id','sd_occ','sd_trl','sd_oid','sd_tid','sd_to'};
corNames={'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot'};
for k=1:6
    for e=1:2
        symbols{end+1}=sprintf('sigma^2_%s,%d(0)',short{k},e); %#ok<AGROW>
        quantities{end+1}=sprintf('%s_%s_event%d',zero,support{k},e); %#ok<AGROW>
    end
    symbols=[symbols {sprintf('sigma_%s,12(0)',short{k}),sprintf('sigma^2_%s_delta(0)',short{k})}]; %#ok<AGROW>
    quantities=[quantities {[zero '_' support{k} '_covariance'],[zero '_' support{k} '_contrast_variance']}]; %#ok<AGROW>
end
for e=1:2
    symbols=[symbols {sprintf('R_%d(0)',e),sprintf('Q_%d(0)',e),sprintf('sigma^2_pto,e,%d(0)',e), ...
        sprintf('alpha_%d(0)',e),sprintf('logsigma_%d(0)',e),sprintf('sigma_%d(0)',e), ...
        sprintf('s_p,%d',e),sprintf('s_sigma,%d',e),sprintf('rho_ps,%d',e)}]; %#ok<AGROW>
    quantities=[quantities {sprintf('%s_POT_event%d',zero,e),sprintf('%s_observation_event%d',selected,e), ...
        sprintf('%s_residual_event%d',selected,e),sprintf('b_%d',e),sprintf('b_sigma_%d',e), ...
        sprintf('sigma_event%d_at0',e),sprintf('sd_id_%d',e),sprintf('sd_id_%d',e+2),sprintf('cor_id_%d_%d',e,e+2)}]; %#ok<AGROW>
end
symbols=[symbols {'rho_p','sigma_pto,12(0)','sigma^2_pto,e_delta(0)'}];
quantities=[quantities {'cor_p',[zero '_POT_covariance'],[selected '_residual_contrast_variance']}];
for k=2:6
    for e=1:2
        symbols{end+1}=sprintf('s_%s,%d',short{k},e);quantities{end+1}=sprintf('%s_%d',sdNames{k},e); %#ok<AGROW>
    end
    symbols{end+1}=['rho_' short{k}];quantities{end+1}=corNames{k}; %#ok<AGROW>
end
for k=1:terms
    for e=1:2
        symbols=[symbols {sprintf('b_dim,%d_%d',e,k),sprintf('b_sigma_dim,%d_%d',e,k)}]; %#ok<AGROW>
        quantities=[quantities {sprintf('b_dim_%d',2*(k-1)+e),sprintf('b_sigma_dim_%d',2*(k-1)+e)}]; %#ok<AGROW>
    end
end
if subject,symbols{end+1}='rho_sigma1,sigma2';quantities{end+1}='cor_id_3_4';end
mapping=table(symbols(:),quantities(:),'VariableNames',{'symbol','quantity'});
assert(numel(unique(mapping.symbol))==height(mapping));
end

function inventory=localDisplayInventory(c,labels)
inventory=table();
for target={'population_marginal','typical_person'}
    map=localVarianceDisplayMap(c.ndim,c.subjectLevel,target{1});
    rows=localInventoryRows('variance_table',target{1},map.symbol,map.quantity,'z=0');
    if isempty(inventory),inventory=rows;else,inventory=[inventory;rows];end %#ok<AGROW>
end
grid=[-1;0;1];if c.ndim==2,grid=[-1 -1;-1 1;0 0;1 -1;1 1];end
for j=1:size(grid,1)
    tag=sprintf('z%+g',grid(j,1));
    if c.ndim==2,tag=sprintf('z1%+g_z2%+g',grid(j,:));end
    for target={'population_marginal','typical_person'}
        prefix=tag;if strcmp(target{1},'typical_person'),prefix=[tag '_typical'];end
        inventory=[inventory;localInventoryRows('surface_SD',target{1},{'sige_pt'}, ...
            {[prefix '_residual_contrast_SD']},tag)]; %#ok<AGROW>
    end
end
if c.subjectLevel
    for p=1:c.nsub
        for kind=1:3
            ending='';if kind~=3,ending=sprintf('_kind%d',kind);end
            quantity={sprintf('P%03d_SEM_relative%s',p,ending),sprintf('P%03d_SEM_absolute%s',p,ending)};
            symbol={sprintf('P%03d_sem_gen_kind%d',p,kind),sprintf('P%03d_sem_dep_kind%d',p,kind)};
            inventory=[inventory;localInventoryRows('subject_SEM','own_person_scale',symbol,quantity,'own_z')]; %#ok<AGROW>
        end
    end
end
assert(all(ismember(inventory.quantity,labels)), ...
    'recovery:inventory','A displayed variance/SD quantity lacks a diagnostic target.');
end

function rows=localInventoryRows(displayKind,target,symbols,quantities,moderatorScope)
n=numel(symbols);types=cell(n,1);rules=types;policyRules=types;
P=psyrat_gamma_difftrt_policy();
for k=1:n
    types{k}=PsyRATGammaDynamicTwoFacetRecovery.precisionType(quantities{k});
    % LEGACY rule text (recorded history; former column mean_precision_rule).
    switch types{k}
        case 'positive_scale',rules{k}='MCSE/mean < .02';
        case 'bounded_coefficient',rules{k}='absolute MCSE < .005';
        otherwise,rules{k}='MCSE/posterior SD < .05';
    end
    % The section 3.2 rule of the quantity's class (Part 2), written from the
    % policy's numbers, as the descriptive policy rows apply it; Part 1
    % applies to every class in addition. For a printed row the production
    % gate applies the same rule and decides; this column decides nothing.
    switch localClassOfType(types{k})
        case 'positive'
            policyRules{k}=sprintf(['MCSE <= %g*|mean| and <= %g*SD; endpoint indicator ESS >= %g; ' ...
                'right-tail k < %g'],P.gate.positive.mcse_rel_mean_max,P.gate.positive.mcse_rel_sd_max, ...
                P.gate.positive.ess_endpoint_min,P.gate.positive.khat_max);
        case 'bounded'
            policyRules{k}=sprintf('absolute MCSE <= %g',P.gate.bounded.mcse_abs_max);
        otherwise
            policyRules{k}=sprintf('MCSE <= %g*SD; endpoint indicator ESS >= %g', ...
                P.gate.signed.mcse_rel_sd_max,P.gate.signed.ess_endpoint_min);
    end
end
rows=table(repmat({displayKind},n,1),repmat({target},n,1),symbols(:),quantities(:),types,rules, ...
    repmat({moderatorScope},n,1),'VariableNames',{'display_kind','surface_target','symbol','quantity', ...
    'quantity_type','legacy_mean_precision_rule','moderator_scope'});
rows.policy_class=cellfun(@localClassOfType,types,'UniformOutput',false);
rows.policy_rule=policyRules;
end

function localTableRow(t,symbol,draws)
ix=find(strcmp(t.symbol,symbol));
assert(isscalar(ix),'recovery:table','Expected exactly one table row for %s.',symbol);
got=[t.estimate(ix) t.ci_lower(ix) t.ci_upper(ix)];
want=[mean(draws) quantile(draws,[.025 .975])];
assert(localError(got,want)<1e-9,'recovery:table','Table row %s has incorrect summaries.',symbol);
end

function [diagnostics,recovery]=localQuantityReports(x,labels,truth,niter,nchains,c,policyForTest)
% Per-quantity reports. Two sets of columns are computed side by side.
%  (1) DESCRIPTIVE policy columns (prefix policy_, the nine criterion columns
%      c_*, and policy_row_ok): the rules of spec section 3.2, through
%      psyrat_mcmc_precision and the thresholds of psyrat_gamma_difftrt_policy,
%      applied to the helper's own targets. See localPolicyRow. The helper's
%      target list is wider than the gated set of section 3.2, so these rows
%      describe precision and decide nothing; only the production gate
%      decides (audit, report.sampling_ok).
%  (2) LEGACY columns, RECORDED HISTORY ONLY (spec section 3.1, "Further
%      requirements", first bullet): the loop below is the pre-Unit-7 code,
%      unchanged except that its two rule columns and its limit column now
%      carry 'legacy_' names. rhat, ess_bulk, ess_tail, mcse_mean,
%      mcse_sd_ratio, posterior_mean, mcse_abs_mean_ratio, quantity_type and
%      is_variance_mean keep their names and their values (they come from
%      psyrat_rank_diagnostics, as before); no decision reads them.
if nargin<7 || isempty(policyForTest)
    P=psyrat_gamma_difftrt_policy();
else
    P=policyForTest;   % test seam only (quantityReports)
end
% The tail area outside the interval, with the summary's own expression and
% the policy's default width (section 3.2, lines 368-372: 95% intervals).
edge=(1-P.default_selection.CI)/2;
policy=repmat(localPolicyTemplate(),size(x,2),1);
n=size(x,2); rh=zeros(n,1); bulk=rh; tail=rh; mcse=rh; ratio=rh;
mu=mean(x,1)'; sigma=std(x,0,1)'; med=median(x,1)'; lo=rh; hi=rh;
quantityType=repmat({'signed_or_raw'},n,1); pointPrecision=true(n,1);
originalPrecision=true(n,1);meanLimit=NaN(n,1);varianceMean=false(n,1);
for k=1:n
    d=psyrat_rank_diagnostics(reshape(x(:,k),niter,nchains));
    rh(k)=d.rhat; bulk(k)=d.ess_bulk; tail(k)=d.ess_tail; mcse(k)=d.mcse_mean; ratio(k)=mcse(k)/sigma(k);
    s=sort(x(:,k)); edges=1+(size(x,1)-1)*[.025 .975];
    lo(k)=interp1((1:size(x,1))',s,edges(1)); hi(k)=interp1((1:size(x,1))',s,edges(2));
    quantityType{k}=PsyRATGammaDynamicTwoFacetRecovery.precisionType(labels{k});
    varianceMean(k)=PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(labels{k});
    if strcmp(quantityType{k},'positive_scale')
        % Support only: a negative draw is impossible for a positive scale and
        % still raises. An all-zero target (mean 0) is valid support and must
        % reach the descriptive policy row below, where the kernel records it
        % as failing (constant draws: 'constant_not_in_contract'); it used to
        % raise here through a second condition, mean > 0, and stop the audit
        % (Sol u07-2). Its relative precision is undefined, so the two legacy
        % columns are false for a mean that is not positive.
        assert(all(x(:,k)>=0),'recovery:precision_type', ...
            'Positive-scale precision target has invalid support: %s.',labels{k});
        meanLimit(k)=PsyRATGammaDynamicTwoFacetRecovery.legacyMeanPrecisionLimit(labels{k},c);
        originalPrecision(k)=mu(k)>0 && mcse(k)/abs(mu(k))<.02;
        pointPrecision(k)=mu(k)>0 && mcse(k)/abs(mu(k))<meanLimit(k);
    elseif strcmp(quantityType{k},'bounded_coefficient')
        assert(all(x(:,k)>=0&x(:,k)<=1),'recovery:precision_type', ...
            'Bounded coefficient has invalid support: %s.',labels{k});
        pointPrecision(k)=mcse(k)<.005;
        originalPrecision(k)=pointPrecision(k);
    end
    % The descriptive policy row: the same draws, in the same chain order.
    policy(k)=localPolicyRow(reshape(x(:,k),niter,nchains),localClassOfType(quantityType{k}),edge,P);
end
% LEGACY (recorded history): this was a numerical precision gate, not proof
% that remote tails were visited. It retained the MCSE/SD rule for every
% target, 2% relative precision for positive scales by default (5% for
% variance means under the stage-5 profile), and absolute MCSE .005 for
% bounded coefficients. Former column names: point_precision_ok ->
% legacy_point_precision_ok; mean_precision_limit ->
% legacy_mean_precision_limit; point_precision_ok_original_2pct ->
% legacy_rule2pct_ok.
diagnostics=table(labels(:),rh,bulk,tail,mcse,ratio,mu,mcse./abs(mu),quantityType,pointPrecision, ...
    'VariableNames',{'quantity','rhat','ess_bulk','ess_tail','mcse_mean','mcse_sd_ratio', ...
    'posterior_mean','mcse_abs_mean_ratio','quantity_type','legacy_point_precision_ok'});
diagnostics.is_variance_mean=varianceMean;
diagnostics.legacy_mean_precision_limit=meanLimit;
diagnostics.legacy_rule2pct_ok=originalPrecision;
% DESCRIPTIVE policy columns (spec section 3.2 rules on the helper's own
% targets; they decide nothing). 'AsArray' keeps one row per element
% and makes every text field a cell column, also when there is one target.
diagnostics=[diagnostics struct2table(policy,'AsArray',true)];
truth=truth(:); standardized=(med-truth)./sigma;
recovery=table(labels(:),truth,mu,med,sigma,lo,hi,truth>=lo&truth<=hi,standardized, ...
    'VariableNames',{'quantity','truth','mean','median','posterior_sd','lower95','upper95','covered95', ...
    'legacy_standardized_error_median'});
% DECISION column (feeds recovery_ok, not sampling_ok): the planted value's
% distance from the posterior MEAN, in posterior SDs (harness item 7:
% "Standardized error uses the posterior mean"). It is computed from this
% function's own mu and sigma, not from the descriptive policy rows, so no
% decision reads those rows. mu=mean(x,1) is the arithmetic mean over all
% niter*nchains pooled draws of the quantity, and sigma=std(x,0,1) is the SD
% of the same draws with divisor N-1. psyrat_mcmc_precision defines its
% mean and sd the same way (mean(x(:)) and std(x(:)), divisor N-1), so the
% two agree up to floating-point summation order; they differ only where
% the kernel handles a degenerate input specially. Nonfinite draws give NaN
% in both. For exactly constant draws the kernel states mean = the value and
% sd = 0, whereas sigma here is 0 or a rounding residue of the computed
% mean; the standardized error is then meaningless in either version, and
% the target's descriptive row and, where it is gated, the gate both fail
% it ('constant_not_in_contract'). A sampled continuous target is not
% constant in a real fit.
recovery.standardized_error_mean=(mu-truth)./sigma;
% DESCRIPTIVE: the chain-aware Monte Carlo standard error of that
% standardized error (MCSE of the mean from the policy row, divided by the
% posterior SD, with the planted value and the SD treated as fixed). It
% shows whether a value near the tolerance is within simulation noise of
% it; recovery_ok does not use it.
recovery.standardized_error_mcse=[policy.policy_mcse_mean]'./sigma;
end

function r=localPolicyTemplate()
% One descriptive policy row with nothing assessed: every number
% unavailable (NaN), every criterion 'unavailable', and policy_row_ok false.
% Only localPolicyRow can turn it into a pass.
crit=localPolicyCriteria();
r=struct('policy_class','','policy_mean',NaN,'policy_sd',NaN,'policy_rhat',NaN, ...
    'policy_ess_bulk',NaN,'policy_ess_tail',NaN,'policy_ess_mean',NaN,'policy_mcse_mean',NaN, ...
    'policy_thr_lower',NaN,'policy_thr_upper',NaN,'policy_ess_lower',NaN,'policy_ess_upper',NaN, ...
    'policy_khat',NaN,'policy_top1_share',NaN,'policy_kernel_status','unavailable', ...
    'policy_kernel_reasons','');
for j=1:size(crit,1), r.(crit{j,1})='unavailable'; end
r.policy_reason='';
r.policy_row_ok=false;
end

function crit=localPolicyCriteria()
% Criterion column, its failure code and its unavailable code. The codes are
% those of psyrat_gamma_difftrt_gate, so a helper row and a gate row for the
% same quantity can be compared reason by reason.
% ONE DIFFERENCE SINCE POLICY VERSION 4 (owner ruling 1 of 2026-11-20). In
% the gate the two codes of the tail-k rule (khat_high, khat_unavailable) no
% longer fail a quantity: a gate row that misses only that rule has the
% outcome 'mean_not_certified', an empty reason, and the code in its column
% not_certified. This descriptive row was left as it was: it still lists
% those codes in policy_reason and still sets policy_row_ok to false for
% them. It decides nothing (class header), so no decision of the helper
% changed; when a helper row is compared with a gate row, compare the
% criterion columns (c_khat is the same on both sides), not policy_reason
% with the gate's reason.
crit={'c_rhat','rhat_high','rhat_unavailable'; ...
    'c_ess_bulk','ess_bulk_low','ess_bulk_unavailable'; ...
    'c_ess_tail','ess_tail_low','ess_tail_unavailable'; ...
    'c_mcse_abs','mcse_abs_high','mcse_unavailable'; ...
    'c_mcse_rel_mean','mcse_rel_mean_high','mcse_unavailable'; ...
    'c_mcse_rel_sd','mcse_rel_sd_high','mcse_unavailable'; ...
    'c_ess_lower','ess_endpoint_low','ess_endpoint_unavailable'; ...
    'c_ess_upper','ess_endpoint_low','ess_endpoint_unavailable'; ...
    'c_khat','khat_high','khat_unavailable'};
end

function r=localPolicyRow(xk,cls,edge,P)
% Descriptive policy row for one helper target: the rules of spec section
% 3.2, read as if the target's 95% interval were printed. It decides
% nothing (see the class header). xk is iterations by chains in sampling
% order. cls is 'bounded', 'positive' or 'signed'.
r=localPolicyTemplate();
r.policy_class=cls;
isB=strcmp(cls,'bounded'); isP=strcmp(cls,'positive'); isS=strcmp(cls,'signed');

% The two interval endpoints at full precision, with the expression the
% summary prints them with (quantile at the tail area and its complement;
% psyrat_gamma_difftrt_gate, local_diagnose_direct). A nonfinite draw leaves
% them NaN, which the kernel reports as an unavailable indicator ESS.
v=xk(:); thr=[NaN NaN];
if all(isfinite(v)), thr=[quantile(v,edge) quantile(v,1-edge)]; end
% The right-tail k is requested for the positive class alone ("Estimators":
% "Right tail only"; the tail rule belongs to that class, lines 405-420).
tailOption='none';
if isP, tailOption=P.gate.positive.khat_tail; end
d=psyrat_mcmc_precision(xk,'thresholds',thr,'tail',tailOption);
r.policy_mean=d.mean; r.policy_sd=d.sd; r.policy_rhat=d.rhat;
r.policy_ess_bulk=d.ess_bulk; r.policy_ess_tail=d.ess_tail; r.policy_ess_mean=d.ess_mean;
r.policy_mcse_mean=d.mcse_mean; r.policy_thr_lower=thr(1); r.policy_thr_upper=thr(2);
if numel(d.ess_at)==2, r.policy_ess_lower=d.ess_at(1); r.policy_ess_upper=d.ess_at(2); end
r.policy_khat=d.khat; r.policy_top1_share=d.top1_share;
r.policy_kernel_status=d.status; r.policy_kernel_reasons=localJoin(d.reasons);

% Every rule in the POSITIVE form, the form that is true only for an
% acceptable value (psyrat_mcmc_precision header, "How a caller must read
% the output", item 2). A criterion passes only when its input is finite AND
% the comparison holds; a NaN makes both false, so an unavailable diagnostic
% is 'unavailable' and fails (section 3.2, "Unavailable diagnostics fail").
% Part 1 for every class (section 3.2, lines 389-390).
r.c_rhat=localJudge(isfinite(d.rhat),d.rhat<P.gate.rhat_max,true);
r.c_ess_bulk=localJudge(isfinite(d.ess_bulk),d.ess_bulk>=P.gate.ess_bulk_min,true);
r.c_ess_tail=localJudge(isfinite(d.ess_tail),d.ess_tail>=P.gate.ess_tail_min,true);
% Bounded (lines 400-403): absolute MCSE only. No relative, tail or endpoint rule.
r.c_mcse_abs=localJudge(isfinite(d.mcse_mean),d.mcse_mean<=P.gate.bounded.mcse_abs_max,isB);
% Positive, item 2 (lines 410-412): MCSE at most 5% of the mean, as a
% product, so nothing is divided. Not applied to signed quantities (Ruling 1:
% "No relative-to-mean rule") nor to bounded coefficients.
r.c_mcse_rel_mean=localJudge(isfinite(d.mcse_mean)&&isfinite(d.mean), ...
    d.mcse_mean<=P.gate.positive.mcse_rel_mean_max*abs(d.mean),isP);
% Positive, item 2, and signed (lines 422-426): MCSE at most 5% of the SD.
% Each class reads its own tolerance.
tolSD=NaN;
if isP, tolSD=P.gate.positive.mcse_rel_sd_max; elseif isS, tolSD=P.gate.signed.mcse_rel_sd_max; end
r.c_mcse_rel_sd=localJudge(isfinite(d.mcse_mean)&&isfinite(d.sd),d.mcse_mean<=tolSD*d.sd,isP||isS);
% Positive, item 3, and signed (lines 413-415, 424-425): indicator ESS of
% at least 1,000 at each endpoint. The specification applies this rule only
% at PRINTED endpoints; this descriptive row applies it at both 95%
% endpoints of every helper target, printed or not, which is one reason the
% row decides nothing.
essMin=NaN;
if isP, essMin=P.gate.positive.ess_endpoint_min; elseif isS, essMin=P.gate.signed.ess_endpoint_min; end
r.c_ess_lower=localJudge(isfinite(r.policy_ess_lower),r.policy_ess_lower>=essMin,isP||isS);
r.c_ess_upper=localJudge(isfinite(r.policy_ess_upper),r.policy_ess_upper>=essMin,isP||isS);
% Positive, item 4 (lines 416-419): the estimated right-tail k below 0.5.
% An unavailable k never passes.
r.c_khat=localJudge(isfinite(d.khat),d.khat<P.gate.positive.khat_max,isP);

% Reasons, mirroring the gate. When a precondition of the kernel failed,
% the cause is reported instead of the criteria that follow from it.
crit=localPolicyCriteria(); reasons={};
if strcmp(d.status,'unavailable')
    if any(strcmp(d.reasons,'nonfinite_draws')), reasons{end+1}='nonfinite_draws'; end
    % This helper reads no model contract. Under the present contract no
    % quantity the helper lists can be named a structural constant (the
    % contract names only conditional-covariance and Cholesky entries;
    % psyrat_gamma_difftrt_gate header, "Structural constants"), so a
    % constant target fails (section 3.2, lines 434-443).
    if any(strcmp(d.reasons,'constant_draws')), reasons{end+1}='constant_not_in_contract'; end
    if any(strcmp(d.reasons,'constant_chain')), reasons{end+1}='constant_chain'; end
    if any(ismember(d.reasons,{'too_few_draws','single_chain','invalid_input'}))||isempty(reasons)
        reasons{end+1}='precision_unavailable';
    end
else
    for j=1:size(crit,1)
        if strcmp(r.(crit{j,1}),'failed'), reasons{end+1}=crit{j,2}; %#ok<AGROW>
        elseif strcmp(r.(crit{j,1}),'unavailable'), reasons{end+1}=crit{j,3}; %#ok<AGROW>
        end
    end
end
% Distinct codes in order of first appearance (the two endpoint criteria
% share their codes).
keep=true(1,numel(reasons));
for j=2:numel(reasons), keep(j)=~any(strcmp(reasons(1:j-1),reasons{j})); end
reasons=reasons(keep);
values=cellfun(@(f)r.(f),crit(:,1)','UniformOutput',false);
part1=all(strcmp(values(1:3),'passed'));
rest=all(ismember(values,{'passed','not_applicable'}));
r.policy_row_ok=part1&&rest&&isempty(reasons);
if ~r.policy_row_ok && isempty(reasons), reasons={'precision_unavailable'}; end
r.policy_reason=localJoin(reasons);
end

function text=localJoin(list)
% Codes joined by ';', and '' for none.
if isempty(list), text=''; else, text=strjoin(reshape(list,1,[]),';'); end
end

function out=localJudge(available,ok,applies)
% Outcome of one criterion: 'passed' needs a finite input AND a true
% positive-form comparison.
if ~applies, out='not_applicable';
elseif isequal(available,true)&&isequal(ok,true), out='passed';
elseif isequal(available,true), out='failed';
else, out='unavailable';
end
end

function yes=localIsTrue(value)
% True only for a logical scalar true: a NaN, an empty value, a number, or
% text is never read as a pass.
yes=islogical(value) && isscalar(value) && value;
end

function out=localOutcome(available,ok)
% Scalar outcome of a sampler criterion, in the same three states.
out=localJudge(available,ok,true);
end

function cls=localClassOfType(type)
% The helper's label categories and the policy classes of section 3.2.
switch type
    case 'positive_scale', cls='positive';
    case 'bounded_coefficient', cls='bounded';
    case 'signed_or_raw', cls='signed';
    otherwise, error('recovery:policyClass','Unknown quantity type %s.',type);
end
end
