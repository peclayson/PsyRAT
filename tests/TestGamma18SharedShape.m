classdef TestGamma18SharedShape < PsyRATTestBase
    methods (Test)
        function reopenedVisitProjection(t)
            rel.family='gamma'; rel.analysis='ic_diff_dynrel_trt_rescor';
            rel.ndim=1; rel.dim_names={'z'}; rel.diff_names={'A';'B'};
            rel.gammascale=1; rel.dispersion=2; rel.engine='cmdstan';
            a=[{'name','n_eff','r_hat',0};cell(1,4)];
            rel.out.labels={'All'}; rel.out.glabels={'All'}; rel.out.elabels=rel.diff_names;
            rel.out.conv=struct('converged',1,'ndivergent',0,'data',{{a}});
            rel.out.ntrials=16; rel.out.nocc=4; rel.out.dimz={[-1;0;1]};
            v=population();
            for k=fieldnames(v)'; rel.out.(k{1})={num2cell(v.(k{1}))}; end
            pd=struct('rel',rel);
            path=[tempname '.mat']; cleanup=onCleanup(@()delete(path));
            save(path,'pd'); saved=load(path,'pd');
            r=psyrat_report(saved.pd,'ngrid',3,'obs',single(20),'nocc',single(2),'reltype',3);
            t.verifyEqual(double(r.strata(1).obs),20);
            t.verifyEqual(double(r.strata(1).nocc),2);
            t.verifyTrue(all(isnan(r.strata(1).sige_pt(:))));
            expected=psyrat_gamma18_draws(v,0,20,2,3);
            t.verifyEqual(r.strata(1).G.pt(2),mean(expected.G),'AbsTol',1e-12);
            t.verifyEqual(r.strata(1).D.pt(2),mean(expected.D),'AbsTol',1e-12);
            t.verifyError(@()psyrat_report(saved.pd,'ngrid',3,'obs',[16 20]),'psyrat:pairedProjection');
            t.verifyError(@()psyrat_report(saved.pd,'ngrid',3,'nocc',2.4),'dynrel:badOccasionCounts');
        end

        function extremeDenominator(t)
            p=population(); n=3; p.rho_e=zeros(n,1);
            p.b_nu=log(6.4)*ones(n,2); p.sd_id=.8*ones(n,2);
            for k={'sd_trl','sd_occ','sd_tid','sd_oid','sd_to'}
                p.(k{1})=zeros(n,2);
            end
            p.cor_p=zeros(n,1); p.b=zeros(n,2);
            good=psyrat_gamma18_draws(p,0,20,1,3);
            t.verifyTrue(all(good.ICCg>.59 & good.ICCg<.62));
            p.b=(log(8.4e307)-.64)/2*ones(n,2);
            t.verifyError(@()psyrat_gamma18_draws(p,0,20,1,3),'psyrat:gamma18Moments');
        end
        function allSevenMatricesAndCoefficientsAgreeWithBenchmark(t)
            here=fileparts(fileparts(mfilename('fullpath')));
            fixture=fullfile(here,'tests','fixtures','gamma18');
            b=readtable(fullfile(fixture,'components.csv'),'TextType','string');
            s=readtable(fullfile(fixture,'scores.csv'));
            p=population();
            for z=[-1 0 1]
                out=psyrat_gamma18_draws(p,z,[20 20],2,3);
                for i=1:numel(p.rho_e)
                    rows=b(b.z==z & b.rho==p.rho_e(i),:);
                    score=s(s.z==z & s.rho==p.rho_e(i),:);
                    t.assertEqual(rows.component',["P","T","V","PT","PV","TV","PTV_e"]);
                    for col=["var_A","var_B","cov_AB","var_difference"]
                        t.verifyEqual(out.(col)(i,:),rows.(col)','AbsTol',1e-9);
                    end
                    t.verifyEqual([out.G(i) out.D(i) out.observation_cov(i) ...
                        out.mean_three_way_cov(i) out.score_cov(i)], ...
                        [score.G score.D score.observation_cov_AB score.three_way_mean_cov_AB ...
                        score.score_cov_AB],'AbsTol',1e-9);
                end
            end
        end

        function copulaTextIsThatOfTheOtherPairedDesigns(t)
            % Gamma 18 takes its copula density from psyrat_shared_gamma_stan_parts, and
            % Gamma 7, 8 and 10 take theirs from psyrat_gamma_copula_tail_lines in
            % psyrat_computevarcomp. The two texts must stay the same, so that a correction
            % of one cannot leave the other behind.
            folder=fullfile(fileparts(mfilename('fullpath')),'golden','stan');
            names={'gamma18_shared_shape','ic_gamma_diff_copula','ic_gamma_diff_copula_fixnu', ...
                'ic_gamma_diff_sserr_copula','ic_gamma_diff_trt_copula','ic_gamma_diff_trt_copula_fixnu'};
            for f={'gamma18_normal_score','biv_scaled_chisq_copula_log_density'}
                text=cell(size(names));
                for k=1:numel(names)
                    code=fileread(fullfile(folder,[names{k} '.stan']));
                    body=regexp(code,['\n(  real ' f{1} '\(real.*?\n  \}\n)'],'tokens','once');
                    t.assertNotEmpty(body,[names{k} ' ' f{1}]); text{k}=body{1};
                end
                t.verifyGreaterThan(numel(text{1}),500);
                for k=2:numel(names), t.verifyEqual(text{k},text{1},[names{k} ' ' f{1}]); end
            end
        end

        function twoModeratorsUseTheSameInteractionAsTheFit(t)
            p=population();
            z=[.6,-.8];
            p.b_dim=repmat([.1 -.2 .3 -.4 .5 -.6],3,1);
            p.b_nu_dim=repmat([-.2 .3 -.4 .5 -.6 .7],3,1);
            q=p;
            terms=[z prod(z)]';
            q.b=q.b+[p.b_dim(:,1:2:end)*terms,p.b_dim(:,2:2:end)*terms];
            q.b_nu=q.b_nu+[p.b_nu_dim(:,1:2:end)*terms,p.b_nu_dim(:,2:2:end)*terms];
            q.b_dim=zeros(3,2); q.b_nu_dim=zeros(3,2);
            expected=psyrat_gamma18_draws(q,0,20,2,3);
            actual=psyrat_gamma18_draws(p,z,20,2,3);
            for key=["cov_AB","var_A","var_B","var_difference","G","D"]
                t.verifyEqual(actual.(key),expected.(key),'AbsTol',1e-12);
            end
            t.verifyError(@()psyrat_gamma18_draws(p,[1 2 2],20,2,3),'psyrat:gamma18Moderator');
            v=psyrat_rel_diffdynrel_trt_shared_gamma(p,[0 z(1)],z(2),20,2,3,.95);
            tab=v.components(v.components.z1==z(1),:);
            t.verifyEqual(tab.cov_AB,mean(actual.cov_AB,1)','AbsTol',1e-12);
            t.verifyEqual(tab.cov_AB_low,quantile(actual.cov_AB,.025,1)','AbsTol',1e-12);
            t.verifyEqual(v.D.pt(2,1),mean(expected.D),'AbsTol',1e-12);
        end

        function refusesCorruptBlocksBeforeScoring(t)
            p=population();
            p.b(2,1)=1i;
            t.verifyError(@()psyrat_gamma18_draws(p,0,20,2,3),'psyrat:gamma18Draws');
            p=population();
            p.cor_t(2)=1.01;
            t.verifyError(@()psyrat_gamma18_draws(p,0,20,2,3),'psyrat:gamma18Draws');
            p=population(); p.sd_oid=p.sd_oid(1,:);
            t.verifyError(@()psyrat_gamma18_draws(p,0,20,2,3),'psyrat:gamma18Draws');
            p=population(); p.rho_e=p.rho_e';
            t.verifyError(@()psyrat_gamma18_draws(p,0,20,2,3),'psyrat:gamma18Draws');
        end

        function blindInteractionControl(t)
            p=population();
            p.b(:)=-1.5*log(2); p.b_nu(:)=log(4); p.rho_e(:)=0;
            for k=["sd_id","sd_occ","sd_trl"]; p.(k)(:)=sqrt(log(2)); end
            for k=["sd_oid","sd_tid","sd_to","cor_p","cor_t","cor_o","cor_pt","cor_po","cor_ot"]
                p.(k)(:)=0;
            end
            x=psyrat_gamma18_draws(p,0,20,2,3);
            t.verifyEqual(x.var_difference,repmat([2 2 2 2 2 2 10],3,1),'AbsTol',1e-11);
            t.verifyEqual(x.G,repmat(40/67,3,1),'AbsTol',1e-11);
            t.verifyEqual(x.D,repmat(4/9,3,1),'AbsTol',1e-11);
        end

        function equalPairsKeepOnePlotCaption(t)
            s.ndim=1; s.ci=.95; s.dim_names={'moderator'};
            st=struct('label','none','obs',20,'obs_ev',[20 20],'nocc',2,'z1',[-1 0 1]);
            st.G=struct('pt',[.5 .6 .7],'ll',[.3 .4 .5],'ul',[.7 .8 .9]);
            s.strata=[st st];
            for k=17:18
                s.paired_gamma_caption=sprintf('Gamma %d. Position-matched trial pairs.',k);
                psyrat_dynrelplot(s);
                c=findall(gcf,'Tag','psyrat_shared_pair_caption');
                t.assertNumElements(c,1);
                t.verifyEqual(c.String,s.paired_gamma_caption);
                f=gcf; b=findall(f,'String','Save figure (PNG/PDF)');
                t.verifyGreaterThan(c.Position(1)*f.Position(3),sum(b.Position([1 3])), ...
                    'The save button covers the start of the caption.');
                close(gcf);
            end
            s=rmfield(s,'paired_gamma_caption');
            psyrat_dynrelplot(s);
            t.verifyEmpty(findall(gcf,'Tag','psyrat_shared_pair_caption'));
            close(gcf);
        end

        function savedPriorScope(t)
            here=fileparts(mfilename('fullpath'));
            code=fileread(fullfile(here,'golden','stan','gamma18_shared_shape.stan'));
            rel.stan_in={splitlines(string(code)),strrep(code,'sd_occ ~ normal(0, 0.35);', ...
                'sd_occ ~ normal(0, 0.5);'),strrep(code,'sd_id ~ normal','sd_id ~ student_t')};
            t.verifyTrue(psyrat_gamma18_mean_scope(rel,1));
            for j=2:4
                t.verifyFalse(psyrat_gamma18_mean_scope(rel,j));
            end
            t.verifyFalse(psyrat_gamma18_mean_scope(struct(),1));
            %Fits saved before the cell coordinates hold the received program.
            received=fileread(fullfile(here,'fixtures','gamma_trt','gamma18_shared_shape.stan'));
            other=strrep(received,'sd_occ ~ normal(0, 0.35);','sd_occ ~ normal(0, 0.42);');
            rel.stan_in={strrep(code,'sd_occ ~ normal(0, 0.35);',sprintf([ ...
                '/*\nsd_occ ~ normal(0, 0.35);\n*/\nsd_occ ~ student_t(3, 0, 0.35);'])), ...
                fileread(fullfile(here,'golden','stan','gamma18_shared_shape__threaded.stan')), ...
                psyrat_gamma_trt_cellcoord(cellstr(splitlines(string(strtrim(other))))), ...
                received,other, ...
                strrep(code,'sd_occ ~ normal(0, 0.35);','sd_occ ~ normal(0, 0.42);')};
            t.verifyFalse(psyrat_gamma18_mean_scope(rel,1));
            for j=2:5
                t.verifyTrue(psyrat_gamma18_mean_scope(rel,j));
            end
            %No emitted program has a prior width that differs from its start-scale cap.
            t.verifyFalse(psyrat_gamma18_mean_scope(rel,6));
            %The threaded form of the received program counts; a width of .5 does not, in
            %either form of the program.
            wide=strrep(received,'sd_occ ~ normal(0, 0.35);','sd_occ ~ normal(0, 0.5);');
            rel.stan_in={fileread(fullfile(here,'fixtures','gamma_trt','gamma18_shared_shape__threaded.stan')), ...
                wide,psyrat_gamma_trt_cellcoord(cellstr(splitlines(string(strtrim(wide)))))};
            t.verifyTrue(psyrat_gamma18_mean_scope(rel,1));
            t.verifyFalse(psyrat_gamma18_mean_scope(rel,2));
            t.verifyFalse(psyrat_gamma18_mean_scope(rel,3));
        end

        function matrixMeasurementsAreRejected(t)
            [trial,visit,person,event]=ndgrid(1:3,1:2,1:20,1:2);
            id=cellstr(compose('P%02d',person(:)));
            time=cellstr(compose('V%d',visit(:)));
            labels=["A","B"];
            event=cellstr(reshape(labels(event(:)),[],1));
            dim1=person(:); y=3+trial(:)/10+person(:)/5;
            meas=[y 100*y];
            T=table(id,time,event,meas,dim1);
            for i=1:2
                if i==2; T=T(strcmp(T.time,'V1'),:); T.time=[]; end
                t.verifyError(@()psyrat_computevarcomp('data',T,'family','gamma', ...
                    'dynrel',2,'diffest',2,'diffwpcov',2,'chains',2,'warmup',50, ...
                    'sampling',50,'showgui',1,'verbose',0,'cmdstanoutdir',tempdir), ...
                    'psyrat:pairedMeasurement');
            end
        end

        function rejectsUnpairedVisit(t)
            [trial,visit,person,event]=ndgrid(1:3,1:2,1:20,1:2);
            id=cellstr(compose('P%02d',person(:)));
            time=cellstr(compose('V%d',visit(:)));
            labels=["A","B"];
            event=cellstr(reshape(labels(event(:)),[],1));
            dim1=person(:); meas=3+trial(:)/10+person(:)/5;
            T=table(id,time,event,meas,dim1);
            T(end,:)=[];
            t.verifyError(@()psyrat_computevarcomp('data',T,'family','gamma','dynrel',2, ...
                'diffest',2,'diffwpcov',2,'chains',2,'warmup',50,'sampling',50, ...
                'showgui',1,'verbose',0,'cmdstanoutdir',tempdir), ...
                'psyrat:gamma18Pairs');
        end
    end
end

function p=population()
p.rho_e=[-.5;0;.6];
repeat=@(x)repmat(x,3,1);
p.b=repeat(log([4 7])); p.b_nu=repeat(log([10 18]));
p.b_dim=repeat([.2 -.1]); p.b_nu_dim=repeat([-.25 .15]);
sd=[.35 .28;.25 .20;.17 .21;.19 .14;.13 .15;.11 .18];
cor=[.45 .55 -.30 -.25 .40 .35];
effects=["sd_id","sd_trl","sd_occ","sd_tid","sd_oid","sd_to"];
correlations=["cor_p","cor_t","cor_o","cor_pt","cor_po","cor_ot"];
for j=1:6
    p.(effects(j))=repeat(sd(j,:));
    p.(correlations(j))=repeat(cor(j));
end
end
