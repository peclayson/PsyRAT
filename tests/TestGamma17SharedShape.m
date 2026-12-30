classdef TestGamma17SharedShape < PsyRATTestBase
    methods (Test)
        function reopenedMissingStratum(t)
            a=[{'name','n_eff','r_hat',0};cell(1,4)];
            rel.family='gamma'; rel.out.labels={'A','B'}; rel.out.glabels={'A','B'};
            for design={'ic_diff_dynrel_rescor','ic_diff_dynrel_trt_rescor'}
                rel.analysis=design{1};
                rel.out.conv=struct('ndivergent',0,'converged',1);
                for missing={struct('ndivergent',0),struct('ndivergent',0,'data',{{a}}), ...
                        struct('ndivergent',0,'data',{{}}),struct('ndivergent',0,'data',{{a,cell(0,4)}})}
                    rel.out.conv=missing{1};
                    [msg,ack]=psyrat_convergence_notice(rel);
                    t.verifyTrue(ack); t.verifySubstring(msg,'unassessed');
                    lines=psyrat_provenance_lines(struct('rel',rel));
                    t.verifySubstring(strjoin(lines,' '),'unassessed');
                    t.verifyFalse(contains(strjoin(lines,' '),'Divergent transitions: 0'));
                end
                rel.out.conv.data={a,a};
                t.verifyEmpty(psyrat_partial_divergences(rel));
                rel.out.conv.ndivergent=7; rel.out.conv.converged=1;
                rel.out.conv=rmfield(rel.out.conv,'data');
                rel.out.conv.diagnostics={struct('format','csv','precision_significant_digits',15,'degraded',false),[]};
                [msg,ack]=psyrat_convergence_notice(rel);
                t.verifyTrue(ack); t.verifySubstring(msg,'Unverified cached count = 7');
                lines=strjoin(psyrat_provenance_lines(struct('rel',rel)),' ');
                t.verifySubstring(lines,'cached verdict');
                t.verifySubstring(lines,'Fit 2 diagnostic metadata unavailable');
                t.verifySubstring(lines,'Unverified cached count = 7');
                rel.out=rmfield(rel.out,'conv');
                [msg,ack]=psyrat_convergence_notice(rel);
                t.verifyTrue(ack); t.verifySubstring(msg,'unassessed');
            end
        end

        function extremeDenominator(t)
            n=4; p=repmat(reshape(eye(2),1,2,2),n,1,1);
            args={'b_nu',log(6.4)*ones(n,2),'b_dim',zeros(n,2),'b_nu_dim',zeros(n,2), ...
                'sd_id',.8*ones(n,2),'sd_trl',zeros(n,2),'cor_id',p,'ndim',1,'z1',0, ...
                'obs',20,'CI',.95,'cor_i',zeros(n,1),'rho_e',zeros(n,1)};
            ordinary=psyrat_rel_diffdynrel_gamma(args{:},'b',zeros(n,2));
            t.verifyGreaterThan(ordinary.ICCg.pt,.59);
            t.verifyLessThan(ordinary.ICCg.pt,.62);
            mixed=args;
            mixed{2}=log(4)*ones(n,2);
            mixed{8}=sqrt(log(1.2))*ones(n,2);
            mixed{10}=sqrt(log(2))*ones(n,2);
            mixed{18}=1; mixed{22}=.9*ones(n,1);
            h=(log(4e307)-log(2.4))/2;
            t.verifyError(@()psyrat_rel_diffdynrel_gamma(mixed{:},'b',h*ones(n,2)),'psyrat:gamma17Draws');
            alpha=(log(8.4e307)-.64)/2;
            t.verifyError(@()psyrat_rel_diffdynrel_gamma(args{:},'b',alpha*ones(n,2)),'psyrat:gamma17Draws');
        end

        function reopenedMatchedCount(t)
            rel.family='gamma'; rel.analysis='ic_diff_dynrel_rescor';
            rel.ndim=1; rel.dim_names={'z'}; rel.diff_names={'A';'B'};
            rel.gammascale=1; rel.dispersion=2; rel.engine='cmdstan';
            a=[{'name','n_eff','r_hat',0};cell(1,4)];
            rel.out.labels={'All'}; rel.out.glabels={'All'}; rel.out.elabels=rel.diff_names;
            rel.out.conv=struct('converged',1,'ndivergent',0,'data',{{a}});
            rel.out.ntrials=16; rel.out.dimz={[-1;0;1]};
            n=4; b=repmat(log([4 7]),n,1);
            v.b=b; v.b_nu=repmat(log([10 18]),n,1);
            v.b_dim=zeros(n,2); v.b_nu_dim=zeros(n,2);
            v.sd_id=repmat([.35 .28],n,1); v.sd_trl=repmat([.25 .20],n,1);
            v.cor_id=repmat(reshape([1 .45;.45 1],1,2,2),n,1,1);
            v.cor_i=zeros(n,1); v.rho_e=zeros(n,1);
            for k=fieldnames(v)'; rel.out.(k{1})={num2cell(v.(k{1}))}; end
            pd=struct('rel',rel);
            path=[tempname '.mat']; cleanup=onCleanup(@()delete(path));
            save(path,'pd'); saved=load(path,'pd');
            r=psyrat_report(saved.pd,'ngrid',3,'obs',20);
            t.verifyEqual(r.strata(1).obs,20);
            t.verifyEqual(r.strata(1).G.pt,.872636*ones(1,3),'AbsTol',5.1e-7);
            original=psyrat_report(saved.pd,'ngrid',3);
            t.verifyEqual(original.strata(1).obs,16);
            t.verifyLessThan(original.strata(1).G.pt(2),r.strata(1).G.pt(2));
            for invalid={0,NaN,[20 30],2.5}
                t.verifyError(@()psyrat_report(saved.pd,'ngrid',3,'obs',invalid{1}),'psyrat:pairedProjection');
            end
        end

        function sharedShapeInitPreservesSingletonDimensions(testCase)
            path = [tempname '.json'];
            cleanup = onCleanup(@() delete(path));
            data = struct('KDIM',1,'NSUB',2,'NTRL',1,'meas1',[3;5],'meas2',[6;8]);
            psyrat_gamma17_init(data,psyrat_default_priors,path);
            raw = fileread(path);
            testCase.verifyTrue(contains(raw,'"b_dim":[[0,0]]'));
            testCase.verifyTrue(contains(raw,'"z_trl":[[0],[0]]'));
            init = jsondecode(raw);
            testCase.verifyEqual(init.b(:)',log([4 7]),'AbsTol',1e-14);
        end

        function partialDivergenceRecord(t)
            %A valid table header, as psyrat_storeconv writes it.
            a=[{'name','n_eff','r_hat',0};cell(1,4)]; b=a; b{1,4}=NaN;
            rel.family='gamma'; rel.analysis='ic_diff_dynrel_rescor';
            rel.out.labels={'A','B'};
            rel.out.conv.data={a,b}; rel.out.glabels={'A','B'};
            line=psyrat_partial_divergences(rel);
            t.verifySubstring(line,'A = 0');
            t.verifySubstring(line,'B = unassessed');
            rel.out.conv.ndivergent=0;
            rel.out.conv.data={b};
            t.verifySubstring(psyrat_partial_divergences(rel),'unassessed');
            rel.out.conv.data={a,a};
            t.verifyEmpty(psyrat_partial_divergences(rel));
        end

        function refusesMalformedDraws(t)
            n=3;
            p=repmat(reshape(eye(2),1,2,2),n,1,1);
            args={'b',zeros(n,2),'b_nu',ones(n,2),'b_dim',zeros(n,2), ...
                'b_nu_dim',zeros(n,2),'sd_id',ones(n,2)/4,'sd_trl',ones(n,2)/4, ...
                'ndim',1,'z1',0,'obs',20,'CI',.95,'cor_i',zeros(n,1)};
            t.verifyError(@()psyrat_rel_diffdynrel_gamma(args{:},'cor_id',p, ...
                'rho_e',.97*ones(n,1)),'psyrat:gamma17Draws');
            p(2,1,2)=1.01; p(2,2,1)=1.01;
            t.verifyError(@()psyrat_rel_diffdynrel_gamma(args{:},'cor_id',p, ...
                'rho_e',zeros(n,1)),'psyrat:gamma17Draws');
        end

        function sharedShapeReliabilityLimits(testCase)
            % Fixed population results from independent design-12 and static
            % paired covariance checks, with a score averaging 20 trials.
            n = 4;
            z = [-1 0 1];
            p = repmat(reshape([1 .45;.45 1],1,2,2),n,1,1);
            common = {'b',repmat(log([4 7]),n,1),'b_nu',repmat(log([10 18]),n,1),...
                'sd_id',repmat([.35 .28],n,1),'sd_trl',repmat([.25 .20],n,1),...
                'cor_id',p,'ndim',1,'z1',z,'obs',20,'CI',.95};
            independent = psyrat_rel_diffdynrel_gamma(common{:},'cor_i',zeros(n,1),...
                'rho_e',zeros(n,1),'b_dim',repmat([.2 -.1],n,1),...
                'b_nu_dim',repmat([-.25 .15],n,1));
            testCase.verifyTrue(all(isnan(independent.residual_covariance.pt)));
            testCase.verifyEqual(independent.residual_covariance.ll,zeros(1,3));
            testCase.verifyEqual(independent.residual_covariance.ul,zeros(1,3));
            testCase.verifyEqual(independent.G.pt,[.878106 .872636 .855388],'AbsTol',5.1e-7);
            testCase.verifyEqual(independent.D.pt,[.848566 .841133 .824212],'AbsTol',5.1e-7);
            fixed = psyrat_rel_diffdynrel_gamma(common{:},'cor_i',.55*ones(n,1),...
                'rho_e',.60*ones(n,1),'b_dim',zeros(n,2),'b_nu_dim',zeros(n,2));
            testCase.verifyTrue(all(isnan(fixed.residual_covariance.pt)));
            testCase.verifyTrue(all(isnan(fixed.sige_pt)));
            testCase.verifyEqual(fixed.residual_covariance.ll,repmat(3.127152,1,3),'AbsTol',5.1e-7);
            testCase.verifyEqual(fixed.residual_covariance.ul,repmat(3.127152,1,3),'AbsTol',5.1e-7);
            testCase.verifyEqual(fixed.G.pt,repmat(.935369,1,3),'AbsTol',5.1e-7);
            testCase.verifyEqual(fixed.D.pt,repmat(.917694,1,3),'AbsTol',5.1e-7);
        end

        function latentCorrelationProducesPairedScoreCovariance(testCase)
            % Contrast the batched projection with direct bivariate quadrature
            % at unequal shapes, both signs, and exact independence.
            nu = [1.4 4; 10 18; 7 40; 3 11];
            rho = [-0.85;0;0.6;0.90];
            alpha = repmat(log([4 7]),4,1);
            sp = repmat([.35 .28],4,1); st = repmat([.25 .2],4,1);
            p = .45*prod(sp,2); t = .55*prod(st,2);
            M = exp(sum(alpha+(sp.^2+st.^2)/2,2));
            [pooled,within] = psyrat_gamma17_rescov(alpha,nu,sp,st,.45,.55,rho);
            for i=1:numel(rho)
                ref = psyrat_gamma_copula_rescov(nu(i,1),nu(i,2),rho(i),1e-10);
                testCase.verifyEqual(within(i),M(i)*exp(p(i)+t(i))*ref.value,'AbsTol',2e-8);
            end
            testCase.verifyEqual(pooled-within,M.*expm1(p).*expm1(t),'AbsTol',2e-13);
            testCase.verifyEqual(within(2),0);
            testCase.verifyGreaterThan(pooled(2),0);
        end
    end
end
