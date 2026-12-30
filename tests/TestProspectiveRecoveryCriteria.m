classdef TestProspectiveRecoveryCriteria < PsyRATTestBase
    % Fixed-input engineering controls only. No sampling or fit replay.
    methods (Test)
        function testGaussian13CountRoutes(t)
            z = -1:.5:1;
            cells = 0;
            for pair = {[9 45],[16 64]}
                n = pair{1};
                for ratio = [false true]
                    sd = [2 1];
                    if ratio, sd = [1 sqrt(n(2)/n(1))]; end
                    R = fixedResult(log(sd),z,n);
                    requests = {[],n,fliplr(n),mean(n)};
                    target = {n,n,fliplr(n),mean(n)};
                    center = zeros(1,4);
                    for j = 1:4
                        S = psyrat_dynrel_summary(R,'ngrid',5,'CI',.95,'obs',requests{j});
                        Y = direct13(R.out,z,target{j});
                        gaussian13CountCheck(R.out,z,target{j},Y,S);
                        center(j) = Y.G.pt(3);
                        cells = cells + 2*2*3*numel(z);
                    end
                    if ratio
                        t.verifyEqual(center(1),center(4),'AbsTol',1e-12);
                    else
                        t.verifyGreaterThan(abs(center(1)-center(3)),1e-12);
                        t.verifyGreaterThan(abs(center(1)-center(4)),1e-12);
                    end
                end
            end
            t.verifyEqual(cells,960);
        end

        function testGaussian13RejectsMisrouting(t)
            n = [9 45]; z = -1:.5:1;
            R = fixedResult(log([2 1]),z,n);
            S = psyrat_dynrel_summary(R,'ngrid',5,'CI',.95);
            Y = direct13(R.out,z,n);
            bad = 'criteria:gaussian13';
            for wrong = {fliplr(n),mean(n),[9 46]}
                d = direct13(R.out,z,wrong{1});
                d.obs = n; % Correct label on incorrect values.
                t.verifyError(@() gaussian13CountCheck(R.out,z,n,d,S),bad);
                s = S;
                s.strata.G = d.G;
                t.verifyError(@() gaussian13CountCheck(R.out,z,n,Y,s),bad);
            end
            s = S; s.strata.obs_ev = fliplr(n);
            t.verifyError(@() gaussian13CountCheck(R.out,z,n,Y,s),bad);
            d = Y; d.D.ul(1) = NaN;
            t.verifyError(@() gaussian13CountCheck(R.out,z,n,d,S),bad);
            d = Y; d.G.ll(end) = [];
            t.verifyError(@() gaussian13CountCheck(R.out,z,n,d,S),bad);
            d = Y; d.D.pt(2) = d.D.pt(2)+1e-8;
            t.verifyError(@() gaussian13CountCheck(R.out,z,n,d,S),bad);
            o = R.out; o.b_sigma{1}{1,1} = Inf;
            t.verifyError(@() gaussian13CountCheck(o,z,n,Y,S),bad);
            o = R.out; o.b_sigma_dim{1}(1,:) = [];
            t.verifyError(@() gaussian13CountCheck(o,z,n,Y,S),bad);
            t.verifyError(@() gaussian13CountCheck(R.out,z,[9 NaN],Y,S),bad);
        end

        function testGaussian13VaryingDrawsAndCovariance(t)
            % Ordered and reversed contrast projections, nonzero trial
            % covariance and interpolated 95% quantiles on distinct draws.
            z = [-1 0 1];
            n = [8 80];
            R = fixedResult(log([3 2.5]),z,n); o = R.out;
            o.b_sigma{1} = num2cell(log([(1:40)'/20+1 (40:-1:1)'/30+1]));
            o.b_sigma_dim{1} = num2cell(repmat([.25 -.1],40,1));
            p = repmat(reshape([6 4.5;4.5 6],1,2,2),40,1,1);
            p(:,1,1) = p(:,1,1) + (1:40)'/50;
            o.id_varcov{1} = num2cell(p);
            o.trl_varcov{1} = num2cell(repmat(reshape([2.25 .5;.5 1.44],1,2,2),40,1,1));
            for counts = {n,fliplr(n),mean(n)}
                d = direct13(o,z,counts{1});
                gaussian13CountCheck(o,z,counts{1},d);
                t.verifyTrue(all(d.D.ll<d.D.ul));
                damaged = o; damaged.b_sigma{1} = flipud(o.b_sigma{1});
                t.verifyError(@() gaussian13CountCheck(damaged,z,counts{1},d),'criteria:gaussian13');
            end
        end

        function testGamma29IndependentPointsBoundsAndFlags(t)
            R = diagonalFixture();
            A = [6 14 8 12;9 9 9 9;11 11 11 11];
            O = [3 3 3 3;3 3 3 3;2 3 4 3];
            R.out.ssinfo{1}{:,{'trls1','trls2','trls3','trls4'}} = A;
            R.out.ssinfo{1}{:,{'occs1','occs2','occs3','occs4'}} = O;
            inventory = zeros(1,3);
            for matched = [true false]
                nt = A(1,:); no = O(1,:);
                if matched, nt = 13*ones(1,4); no = 4*ones(1,4); end
                for rt = 1:3
                    s = psyrat_dynrel_summary(R,'ngrid',3,'obs',nt,'nocc',no,'reltype',rt,'CI',.95);
                    st = s.strata;
                    t.assertEqual(st.obs_ev,nt);
                    t.assertEqual(st.nocc_ev,no);
                    T = st.ssrel_table;
                    t.assertEqual(T.id2,(1:3)');
                    t.assertEqual(T.reltype,rt*ones(3,1));
                    t.verifyEqual([T.invalid_frac T.invalid_frac_std T.n_floored T.n_floored_occ],zeros(3,4));
                    t.verifyEqual(st.invalid_frac,zeros(1,3));
                    t.verifyEqual(T.n_draws,3*ones(3,1));
                    for row = 1:3
                        inventory = inventory + check29row(T,row,'',A(row,:),O(row,:),rt);
                        inventory = inventory + check29row(T,row,'_std',nt,no,rt);
                    end
                    [g,d] = independent29(nt,no,1);
                    for key = {'G','D'}
                        x = st.(key{1});
                        draws = g(:,rt);
                        if strcmp(key{1},'D'), draws = d(:,rt); end
                        t.verifyEqual(x.n_excluded,zeros(1,3));
                        t.verifyEqual(x.ll,min(draws)*ones(1,3),'AbsTol',1e-12);
                        t.verifyEqual(x.ul,max(draws)*ones(1,3),'AbsTol',1e-12);
                        if matched
                            t.verifyEqual(x.pt,mean(draws)*ones(1,3),'AbsTol',1e-12);
                        else
                            t.verifyTrue(all(isnan(x.pt)));
                        end
                    end
                end
            end
            t.verifyEqual(inventory,[42 30 144]);
            T.gen_pt(1) = .5;
            t.verifyError(@() check29row(T,1,'',A(1,:),O(1,:),3),'criteria:gamma29Row');
            T.dep_pt(2) = NaN;
            t.verifyError(@() check29row(T,2,'',A(2,:),O(2,:),3),'criteria:gamma29Row');
        end

        function testGamma29ReferenceWithCorrelatedEvents(t)
            % The held recovery test of analysis 29 plants correlated events
            % (TestGammaDodDynrelTrtLsRecovery, localTruth). These are its SDs
            % and correlations, one row or matrix each for person, trial,
            % occasion, person x trial, person x occasion, trial x occasion.
            alpha = log([5.5 4 5.3 5.1]);
            logSigma = [.606 1.006 .640 .660];
            sd = [.40 .38 .42 .39;.20 .18 .22 .19;.12 .10 .14 .11; ...
                .16 .14 .18 .15;.09 .07 .11 .08;.06 .05 .08 .07];
            equal = @(r) (1-r)*eye(4)+r;
            R = {[1 .7 .4 .4;.7 1 .4 .4;.4 .4 1 .7;.4 .4 .7 1], ...
                equal(.25),equal(.20),equal(.15),equal(.10),equal(.12)};
            C = zeros(4,4,6);
            for k = 1:6, C(:,:,k) = diag(sd(k,:))*R{k}*diag(sd(k,:)); end
            nt = 13*ones(1,4); no = 4*ones(1,4);
            [G,D] = gamma29Reference(alpha,logSigma,C,nt,no);

            % PsyRAT's own value from the same parameters, as one draw. The
            % events are not measured together, so the coefficients have no
            % error covariance (owner ruling, 2026-11-09).
            R8 = blkdiag(R{1},eye(4));
            args = {'ndim',1,'z1',0,'obs',nt,'nocc',no,'CI',.95,'b',alpha, ...
                'b_sigma',logSigma,'b_dim',zeros(1,4),'b_sigma_dim',zeros(1,4), ...
                'sd_id',[sd(1,:) .3*ones(1,4)],'cor_id',reshape(R8,1,8,8)};
            blocks = {'trl','occ','tid','oid','to'};
            for k = 1:5
                args = [args {['sd_' blocks{k}],sd(k+1,:), ...
                    ['cor_' blocks{k}],reshape(R{k+1},1,4,4)}]; %#ok<AGROW>
            end
            for rt = 1:3
                s = psyrat_rel_dodiffdynrel_trt_gamma_ls(args{:},'reltype',rt);
                t.verifyEqual([s.G.pt s.D.pt],[G(rt) D(rt)],'AbsTol',1e-12);
            end
            % CE, CS and CES from a separate calculation. G of the last row
            % is the target of the held test.
            t.verifyEqual([G(:) D(:)],[.918956704 .885644391; ...
                .915306556 .874840962;.875881879 .809173354],'AbsTol',1e-9);
        end

        function testGamma29UnequalRecoveryAbstention(t)
            R = diagonalFixture();
            nt = [12 15 10 13]; no = [2 2 2 2];
            R.out.ntrials = nt'; R.out.nocc = no';
            R.out.ssinfo{1}{:,{'trls1','trls2','trls3','trls4'}} = repmat(nt,3,1);
            R.out.ssinfo{1}{:,{'occs1','occs2','occs3','occs4'}} = repmat(no,3,1);
            [s,st] = gamma29Projection(R,nt,no);
            gamma29RequireWithheld(s,st,3,3);
            bad = 'criteria:withholding';
            for key = {'G','D'}
                a = s; a.(key{1}).pt = .7;
                t.verifyError(@() gamma29RequireWithheld(a,st,3,3),bad);
                b = st; b.(key{1}).pt(2) = .7;
                t.verifyError(@() gamma29RequireWithheld(s,b,3,3),bad);
            end
            for key = {'gen_pt','dep_pt','gen_pt_std','dep_pt_std'}
                b = st; b.ssrel_table.(key{1})(1) = .75;
                t.verifyError(@() gamma29RequireWithheld(s,b,3,3),bad);
            end
            b = st; b.ssrel_table.dep_ll(3) = NaN;
            t.verifyError(@() gamma29RequireWithheld(s,b,3,3),bad);
            b = st; b.dod_flags.n_invalid = 1;
            t.verifyError(@() gamma29RequireWithheld(s,b,3,3),bad);
            b = st; b.ssrel_table.invalid_frac_std(1) = .25;
            t.verifyError(@() gamma29RequireWithheld(s,b,3,3),bad);
            a = s; a.D.n_excluded = 1;
            t.verifyError(@() gamma29RequireWithheld(a,st,3,3),bad);
        end

        function testGamma29MatchedRecoveryAndMidranks(t)
            [s,T,u] = matchedFixture();
            result = gamma29RecoveryScore(s,T([3 1 2],:),u);
            t.verifyTrue(result.passed);
            t.verifyLessThanOrEqual(result.error,1e-12);
            t.verifyEqual(result.rho,1);
            % Ties are intentional. Untied ranks would give a different answer.
            u.people = [.1;.1;.9];
            T.gen_pt_std = [.2;.5;.5];
            r = gamma29RecoveryScore(s,T,u);
            t.verifyEqual(r.rho,.5);
            t.verifyTrue(r.passed);
            T.gen_pt_std = [.2;.6;.5];
            r = gamma29RecoveryScore(s,T,u);
            t.verifyLessThan(r.rho,.5);
            t.verifyFalse(r.passed);
            T.gen_pt_std = [.2;.5;.5];
            s.G.pt = .06; u.population = 0;
            r = gamma29RecoveryScore(s,T,u);
            t.verifyTrue(r.passed);
            s.G.pt = .06+eps(.06);
            r = gamma29RecoveryScore(s,T,u);
            t.verifyFalse(r.passed);
        end

        function testGamma29RejectsInvalidInputs(t)
            [s,T,u] = matchedFixture();
            bad = 'criteria:gamma29';
            for x = [NaN Inf -Inf]
                a = s; a.G.pt = x;
                t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
                a = s; a.G.ll = x;
                t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
                v = u; v.population = x;
                t.verifyError(@() gamma29RecoveryScore(s,T,v),bad);
                v = u; v.people(1) = x;
                t.verifyError(@() gamma29RecoveryScore(s,T,v),bad);
                B = T; B.gen_pt_std(2) = x;
                t.verifyError(@() gamma29RecoveryScore(s,B,u),bad);
            end
            for z = {eps,[],[-1 0 1],NaN}
                a = s; a.z1 = z{1};
                t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
            end
            for x = {[],u.people(1:2),u.people',ones(3,1),nan(3,1)}
                v = u; v.people = x{1};
                t.verifyError(@() gamma29RecoveryScore(s,T,v),bad);
            end
            for x = {nan(3,1),ones(3,1),[.1;.2;1.1]}
                B = T; B.gen_pt_std = x{1};
                t.verifyError(@() gamma29RecoveryScore(s,B,u),bad);
            end
            for ids = {["P1";"P2";"P1"],["P1";"X";"P3"],["P1";"P2";""], ...
                    ["P1";missing;"P3"],["P2";"P1";"P3"]}
                B = T; B.id = ids{1};
                t.verifyError(@() gamma29RecoveryScore(s,B,u),bad);
                v = u; v.ids = ids{1};
                t.verifyError(@() gamma29RecoveryScore(s,T,v),bad);
            end
            t.verifyError(@() gamma29RecoveryScore(s,T(1:2,:),u),bad);
            a = s; a.obs(1) = 12;
            t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
            a = s; a.G.n_excluded = 1;
            t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
            a = s; a.invalid_frac = 1/3;
            t.verifyError(@() gamma29RecoveryScore(a,T,u),bad);
            for field = {'z1','id2','trls3_std','occs1_std','gen_n_excluded_std','invalid_frac_std'}
                B = T; B.(field{1})(2) = B.(field{1})(2)+1;
                t.verifyError(@() gamma29RecoveryScore(s,B,u),bad);
            end
        end
    end
end

function Y = direct13(o,z,n)
Y = psyrat_rel_diffdynrel('id_varcov',cell2mat(o.id_varcov{1}), ...
    'trl_varcov',cell2mat(o.trl_varcov{1}),'b_sigma',cell2mat(o.b_sigma{1}), ...
    'b_sigma_dim',cell2mat(o.b_sigma_dim{1}),'ndim',1,'z1',z,'obs',n,'CI',.95);
end

function [surface,T,u] = matchedFixture()
R = diagonalFixture();
% Asymmetric grid with no zero. Set participant residual SD multipliers
% independently of the typical-person intercept, with a deliberate tie.
u.z = [-1;.5;.5]; u.ids = ["P1";"P2";"P3"]; u.n = 3; u.draws = 3;
R.out.dimz = {u.z}; R.out.ssinfo{1}.z1 = u.z;
% A nearest-grid evaluation gives a different population value.
R.out.b_sigma_dim = {num2cell(.1*ones(3,4))};
u.trials = 13*ones(1,4); u.visits = 4*ones(1,4);
scales = [1 2 2];
for j = 1:4
    key = sprintf('er_var_ss%d',j);
    R.out.(key){1} = num2cell(cell2mat(R.out.(key){1})+log(scales)-.1*u.z');
end
[surface,st] = gamma29Projection(R,u.trials,u.visits);
assert(~any(st.z1==0) && all(abs(surface.G.pt-st.G.pt)>1e-12));
T = st.ssrel_table;
g = independent29(u.trials,u.visits,1);
u.population = mean(g(:,3));
u.people = zeros(3,1);
for j = 1:3
    g = independent29(u.trials,u.visits,scales(j));
    u.people(j) = mean(g(:,3));
end
end

function inventory = check29row(T,row,suffix,nt,no,rt)
check = @(ok) assert(ok,'criteria:gamma29Row','Wrong counts, bounds, flags or means.');
for j = 1:4
    check(T.(sprintf('trls%d%s',j,suffix))(row)==nt(j));
    check(T.(sprintf('occs%d%s',j,suffix))(row)==no(j));
end
held = any(nt~=nt(1)) || any(no~=no(1));
status = "matched counts";
if held, status = "withheld (unequal counts)"; end
check(isequal(T.(['gd_mean_status' suffix])(row),status));
[g,d] = independent29(nt,no,1);
for key = {'gen','dep'}
    name = key{1};
    draws = g(:,rt);
    if strcmp(name,'dep'), draws = d(:,rt); end
    field = @(stat) T.([name '_' stat suffix])(row);
    check(field('n_excluded')==0);
    check(abs(field('ll')-min(draws))<=1e-12 && abs(field('ul')-max(draws))<=1e-12);
    if held
        check(isnan(field('pt')));
    else
        check(abs(field('pt')-mean(draws))<=1e-12);
    end
end
inventory = [2*held 2*(~held) 4];
end

function [G,D] = independent29(nt,no,multiplier)
v = log1p([.18 .12 .06 .02 .025 .01]);
C = eye(4).*reshape(v,1,1,6);
alpha = log([5 2 7 3])-sum(v)/2;
G = zeros(3); D = zeros(3);
for i = 1:3
    [a,b] = gamma29Reference(alpha,log(i*multiplier*[.7 1.1 .8 1.2]),C,nt,no);
    G(i,:) = a'; D(i,:) = b';
end
end

function rel = fixedResult(logSd, z, pair)
draws = 4;
person = [6 4.5; 4.5 6];
trial = diag([2.25 1.44]);
personCorr = blkdiag([1 .75; .75 1], eye(2));
asCovDraws = @(m) num2cell(repmat(reshape(m, [1 size(m)]), draws, 1, 1));
asRowDraws = @(row) num2cell(repmat(row, draws, 1));
rel.analysis = 'ic_diff_dynrel_sserrvar';
rel.family = 'gaussian';
rel.ndim = 1;
rel.dim_names = {'synthetic moderator'};
out.labels = {'synthetic stratum'};
out.dimz = {z'};
out.ntrials = mean(pair);
out.ntrials_ev = pair';
out.id_varcov = {asCovDraws(person)};
out.trl_varcov = {asCovDraws(trial)};
out.b_sigma = {asRowDraws(logSd)};
out.b_sigma_dim = {asRowDraws([.25 -.10])};
out.b_dim = {asRowDraws([1 .5])};
out.sd_id = {asRowDraws([sqrt(6) sqrt(6) .4 .3])};
out.L_id = {asCovDraws(chol(personCorr, 'lower'))};
out.er_var_ss1 = {num2cell(repmat(logSd(1), draws, numel(z)))};
out.er_var_ss2 = {num2cell(repmat(logSd(2), draws, numel(z)))};
indices = (1:numel(z))';
out.ssinfo = {table(indices, indices, z', repmat(pair(1), numel(z), 1), ...
    repmat(pair(2), numel(z), 1), repmat(mean(pair), numel(z), 1), ...
    'VariableNames', {'id', 'id2', 'z1', 'trls1', 'trls2', 'trls'})};
rel.out = out;
end

function R = fixture(ndim)
R.analysis = 'ic_dodiff_dynrel_sserrvar_trt';
R.family = 'gamma';
R.gammascale = 2;
R.filename = 'synthetic.psyrat';
R.ndim = ndim;
R.dim_names = {'x'};
R.dod_map = {'E1','E2','E3','E4'};
o.labels = {'none'};
o.dod_labels = struct('inference_framework','synthetic');
o.ntrials = [6;14;8;12];
o.nocc = 3*ones(4,1);
z = [-1;0;1];
o.dimz = {z};
T = table(["P1";"P2";"P3"],(1:3)',z,'VariableNames',{'id','id2','z1'});
if ndim == 2
    R.dim_names = {'x','y'};
    T.z2 = [1;-1;0];
    o.dimz = {[z T.z2]};
end
n = 3;
x.b = repmat(log([5 2 7 3]),n,1);
x.b_sigma = log([1;2;3]*[.7 1.1 .8 1.2]);
x.b_dim = .03*ones(n,4,2*ndim-1);
x.b_sigma_dim = .01*ones(n,4,2*ndim-1);
x.sd_id = repmat([.2 .3 .4 .5 .1 .2 .3 .4],n,1);
x.cor_id = repmat(reshape(eye(8),1,8,8),n,1,1);
for f = {'trl','occ','tid','oid','to'}
    x.(['sd_' f{1}]) = repmat([.05 .1 .15 .2],n,1);
    x.(['cor_' f{1}]) = repmat(reshape(eye(4),1,4,4),n,1,1);
end
for k = 1:4
    T.(sprintf('trls%d',k)) = [o.ntrials(k);10;10];
    T.(sprintf('occs%d',k)) = [2;2;k];
    x.(sprintf('mu_ss%d',k)) = repmat(x.b(:,k),1,3);
    x.(sprintf('er_var_ss%d',k)) = repmat(x.b_sigma(:,k),1,3);
end
o.ssinfo = {T};
for f = reshape(fieldnames(x),1,[])
    o.(f{1}) = {num2cell(x.(f{1}))};
end
R.out = o;
end

function R = diagonalFixture()
% Independent cells, no covariate or participant effects. Choose log
% variances so exponentiating gives six simple multiplicative factors.
R = fixture(1);
o = R.out;
v = log1p([.18 .12 .06 .02 .025 .01]);
b = repmat(log([5 2 7 3])-sum(v)/2,3,1);
o.b = {num2cell(b)};
o.b_dim = {num2cell(zeros(3,4))};
o.b_sigma_dim = {num2cell(zeros(3,4))};
o.sd_id{1}(:,1:4) = num2cell(repmat(sqrt(v(1)),3,4));
roles = {'sd_trl','sd_occ','sd_tid','sd_oid','sd_to'};
for k = 1:numel(roles)
    o.(roles{k}) = {num2cell(repmat(sqrt(v(k+1)),3,4))};
end
for k = 1:4
    o.(sprintf('mu_ss%d',k)) = {num2cell(repmat(b(:,k),1,3))};
end
R.out = o;
end
