classdef TestGammaDynamicTwoFacetDerivation < PsyRATTestBase
    % Independent numerical oracle for Gamma dynamic two-facet differences.
    % Normal quadrature supplies centered multiplicative-factor moments; a
    % support-union expansion supplies all seven observed-scale components.
    % Production converters are used only on the actual/result side.
    % A separate cell-pair covariance enumeration verifies count projection.

    methods (Test)
        function testAllComponentsAgainstIntegratedFactorMoments(testCase)
            f = localFixture();
            for z = [-0.8 0.1 0.7; 0.4 -0.6 0.3]
                ref = localReference(f, z, 'population_marginal', [0 0]);
                [a, ell] = localPredictors(f, z);
                for e = 1:2
                    s = f.s(e,:);
                    got = psyrat_gamma_varcomps_trt_ls_stable(a(e), s(1), s(2), ...
                        s(3), s(4), s(5), s(6), ell(e), f.sw(e));
                    actual = [got.sigma_p2 got.sigma_o2 got.sigma_t2 ...
                        got.sigma_po2 got.sigma_pt2 got.sigma_ot2];
                    testCase.verifyEqual(actual, ref.var(e,1:6), 'AbsTol', 3e-11);
                    testCase.verifyEqual(got.var_mu, sum(ref.var(e,:)), 'AbsTol', 5e-11);
                    testCase.verifyEqual(got.e_cond_var, ref.noise(e), 'AbsTol', 3e-12);
                    testCase.verifyEqual(got.sigma_res2, ref.var(e,7)+ref.noise(e), 'AbsTol', 5e-11);
                    testCase.verifyEqual(got.total_var, sum(ref.var(e,:))+ref.noise(e), 'AbsTol', 5e-11);
                    r = psyrat_gamma_mean_remainder_trt(a(e), s(1), s(2), ...
                        s(3), s(4), s(5), s(6));
                    testCase.verifyEqual(r, ref.var(e,7), 'AbsTol', 3e-11);
                end
                s = f.s; c = f.rho;
                got = psyrat_gamma_crosscov_trt_stable(a(1), s(1,1), s(1,2), s(1,3), ...
                    s(1,4), s(1,5), s(1,6), a(2), s(2,1), s(2,2), s(2,3), ...
                    s(2,4), s(2,5), s(2,6), c(1), c(2), c(3), c(4), c(5), c(6));
                actual = [got.cov_p got.cov_o got.cov_t got.cov_po ...
                    got.cov_pt got.cov_ot got.cov_res];
                testCase.verifyEqual(actual, ref.cov, 'AbsTol', 5e-11);
                testCase.verifyEqual(got.cov_mu_total, sum(ref.cov), 'AbsTol', 5e-11);
                for k = 1:7
                    M = [ref.var(1,k) ref.cov(k); ref.cov(k) ref.var(2,k)];
                    testCase.verifyGreaterThanOrEqual(min(eig(M)), -2e-12);
                end
            end
        end

        function testIndependentObservationsRetainMeanThreeWayCovariance(testCase)
            f = localFixture();
            ref = localReference(f, [0;0], 'population_marginal', [0 0]);
            testCase.verifyGreaterThan(abs(ref.cov(7)), 0.01);
            % The factor moments know nothing about an observation copula.
            % Removing the cross-event trial blocks is a different model.
            independent = f;
            independent.rho([3 5 6]) = 0;
            zero = localReference(independent, [0;0], 'population_marginal', [0 0]);
            testCase.verifyEqual(zero.cov([3 5 6 7]), zeros(1,4), 'AbsTol', 1e-12);
            testCase.verifyEqual(zero.cov([1 2 4]), ref.cov([1 2 4]), 'AbsTol', 1e-12);
        end

        function testExactOverlapMatchesDirectCovarianceOfCellAverages(testCase)
            f = localFixture();
            ref = localReference(f, [0.3;-0.7], 'population_marginal', [0 0]);
            for n = [3 3; 3 7; 7 3]'
                counts = n'; no = 4;
                d = localProjected(ref, counts, no, 'exact');
                direct = localDirectAverageVariance(ref, counts, no);
                testCase.verifyEqual(sum(d), direct, 'AbsTol', 8e-11);
                testCase.verifyGreaterThanOrEqual(min(d), -2e-12);
                harmonic = localProjected(ref, counts, no, 'harmonic');
                if counts(1) == counts(2)
                    testCase.verifyEqual(d, harmonic, 'AbsTol', 1e-13);
                else
                    testCase.verifyGreaterThan(abs(sum(harmonic)-direct), 1e-3, ...
                        'Unequal-count harmonic scaling must not masquerade as exact overlap.');
                end
            end
        end

        function testNewSurfacesUseExactCountsAndExplicitScaleTarget(testCase)
            f = localFixture();
            z1 = [-0.7 0.2]; z2 = [-0.4 0.6];
            for reltype = 1:3
                for target = {'population_marginal','typical_person'}
                    args = localArgs(f);
                    out = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                        'z1', z1, 'z2', z2, 'obs', [3 7], 'nocc', 4, ...
                        'reltype', reltype, 'surface_target', target{1});
                    for i = 1:numel(z1)
                        for j = 1:numel(z2)
                            ref = localReference(f, [z1(i);z2(j)], target{1}, [0 0]);
                            m = localMetrics(ref, [3 7], 4, reltype);
                            testCase.verifyEqual(out.G.pt(i,j), m.G, 'AbsTol', 2e-12);
                            testCase.verifyEqual(out.D.pt(i,j), m.D, 'AbsTol', 2e-12);
                            testCase.verifyEqual(out.ICCg.pt(i,j), m.ICCg, 'AbsTol', 2e-12);
                            testCase.verifyEqual(out.ICCd.pt(i,j), m.ICCd, 'AbsTol', 2e-12);
                            sd = sqrt(sum(ref.var(:,7))+sum(ref.noise)-2*ref.cov(7));
                            testCase.verifyEqual(out.sige_pt(i,j), sd, 'AbsTol', 3e-12);
                        end
                    end
                end
            end
        end

        function testSubjectResultsUseOwnScaleAndOwnZWithPopulationSignal(testCase)
            f = localFixture(); args = localArgs(f); nd = 6;
            % Rows deliberately differ from Stan subject-column ordering.
            idtable = table([103;101;102], [3;1;2], [-0.6;0.2;0.7], ...
                [0.3;-0.4;0.5], [3;5;7], [7;3;4], [5;4;5.5], ...
                [4;4;4], [4;4;4], 'VariableNames', ...
                {'id','id2','z1','z2','trls1','trls2','trls','occs1','occs2'});
            % Subject effects by Stan column, not table row.
            w = [-0.4 0.3 0; 0.25 -0.2 0];
            ss1 = repmat(f.ell(1)+w(1,:), nd, 1);
            ss2 = repmat(f.ell(2)+w(2,:), nd, 1);
            for reltype = 1:3
                [gen,dep] = psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:}, ...
                    'er_ss1', ss1, 'er_ss2', ss2, 'idtable', idtable, ...
                    'nocc', 4, 'reltype', reltype);
                testCase.verifyEqual(gen.id, idtable.id);
                testCase.verifyEqual(gen.id2, idtable.id2);
                for p = 1:height(idtable)
                    z = [idtable.z1(p);idtable.z2(p)];
                    own = w(:,idtable.id2(p))';
                    ref = localReference(f, z, 'subject', own);
                    m = localMetrics(ref, [idtable.trls1(p) idtable.trls2(p)], 4, reltype);
                    testCase.verifyEqual(gen.rel_pt(p), m.G, 'AbsTol', 2e-12);
                    testCase.verifyEqual(dep.rel_pt(p), m.D, 'AbsTol', 2e-12);
                    testCase.verifyEqual(gen.icc_pt(p), m.ICCg, 'AbsTol', 2e-12);
                    testCase.verifyEqual(dep.icc_pt(p), m.ICCd, 'AbsTol', 2e-12);
                    testCase.verifyEqual(gen.sem_pt(p), m.SEMg, 'AbsTol', 3e-12);
                    testCase.verifyEqual(dep.sem_pt(p), m.SEMd, 'AbsTol', 3e-12);
                    if all(own == 0)
                        typ = localReference(f, z, 'typical_person', [0 0]);
                        pop = localReference(f, z, 'population_marginal', [0 0]);
                        testCase.verifyEqual(ref.noise, typ.noise, 'AbsTol', 1e-13);
                        testCase.verifyGreaterThan(min(pop.noise-ref.noise), 0.02);
                    end
                end
            end
        end

        function testGroupScaleHeterogeneityChangesNoiseOnly(testCase)
            f = localFixture(); z = [0.2;-0.3];
            pop = localReference(f, z, 'population_marginal', [0 0]);
            typ = localReference(f, z, 'typical_person', [0 0]);
            testCase.verifyEqual(pop.var, typ.var, 'AbsTol', 0);
            testCase.verifyEqual(pop.cov, typ.cov, 'AbsTol', 0);
            testCase.verifyEqual(pop.noise./typ.noise, exp(2*f.sw.^2), 'AbsTol', 2e-13);
            args = localArgs(f);
            p = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                'z1', z(1), 'z2', z(2), 'obs', [3 7], 'nocc', 4, ...
                'surface_target', 'population_marginal');
            t = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                'z1', z(1), 'z2', z(2), 'obs', [3 7], 'nocc', 4, ...
                'surface_target', 'typical_person');
            testCase.verifyLessThan(p.G.pt, t.G.pt);
            testCase.verifyLessThan(p.D.pt, t.D.pt);
        end

        function testNewTargetRejectsUnsupportedOccasionsAndObservationCoupling(testCase)
            f = localFixture(); args = localArgs(f);
            testCase.verifyError(@() psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls( ...
                args{:}, 'z1', 0, 'z2', 0, 'obs', [3 7], 'nocc', 4, ...
                'rho', zeros(6,1)), 'varargin:nonconcurrent');
            people = table(1,1,0,0,3,7,5,4,3, 'VariableNames', ...
                {'id','id2','z1','z2','trls1','trls2','trls','occs1','occs2'});
            testCase.verifyError(@() psyrat_ssrel_diffdynrel_trt_gamma_ls( ...
                args{:}, 'er_ss1', repmat(f.ell(1),6,1), ...
                'er_ss2', repmat(f.ell(2),6,1), 'idtable', people, 'nocc', 4), ...
                'varargin:occasions');
        end

        function testTinyObservationVarianceSurvivesLargeMeanVariance(testCase)
            % Only person location varies, so every mean-surface interaction
            % is exactly zero. Subtracting the large person variance from the
            % total variance loses this tiny but legitimate noise term.
            f = localFixture();
            f.b = log([1000 900]); f.ell=log([1e-6 2e-6]);
            f.s(:)=0; f.s(:,1)=[.6;.45]; f.sw=[0 0];
            f.bd(:)=0; f.bs(:)=0;
            args=localArgs(f);
            out=psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, ...
                'z1',0,'z2',0,'obs',[3 7],'nocc',4);
            noise=exp(2*f.ell);
            testCase.verifyEqual(out.sige_pt,sqrt(sum(noise)),'RelTol',2e-12);
            people=table(1,1,0,0,3,7,5,4,4,'VariableNames', ...
                {'id','id2','z1','z2','trls1','trls2','trls','occs1','occs2'});
            [gen,dep]=psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:}, ...
                'er_ss1',repmat(f.ell(1),6,1),'er_ss2',repmat(f.ell(2),6,1), ...
                'idtable',people,'nocc',4,'reltype',3);
            expected=sqrt(noise(1)/12+noise(2)/28);
            testCase.verifyEqual(gen.sem_pt,expected,'RelTol',2e-12);
            testCase.verifyEqual(dep.sem_pt,expected,'RelTol',2e-12);
        end
    end
end

function f = localFixture()
% All facet SDs, slopes and correlations differ; negative cross-correlations
% ensure a sign or facet-order mistake cannot hide behind symmetric fixtures.
f.b = log([5 7]);
f.ell = log([0.8 1.1]);
f.bd = [0.12 -0.08 0.035; -0.09 0.14 -0.025];
f.bs = [-0.10 0.06 0.045; 0.08 -0.05 -0.03];
f.s = [.35 .17 .23 .13 .19 .11; .31 .21 .16 .15 .14 .18];
f.rho = [.45 -.30 .55 .40 -.25 .35];
f.sw = [.27 .36];
end

function [a,ell] = localPredictors(f,z)
x = [z(1);z(2);z(1)*z(2)];
a = f.b + (f.bd*x)';
ell = f.ell + (f.bs*x)';
end

function out = localReference(f,z,target,person_scale)
% Numerical quadrature of the latent NORMAL distribution, not production
% lognormal-component formulas. Each factor is centered by its numerically
% integrated mean before its second moments are integrated.
[nodes,weights] = localNormalQuadrature(32);
[a,ell] = localPredictors(f,z);
mf = zeros(2,6); q = zeros(2,6); qc = zeros(1,6);
for k = 1:6
    for e = 1:2
        x = exp(f.s(e,k)*nodes);
        mf(e,k) = weights'*x;
        centered = x/mf(e,k)-1;
        q(e,k) = weights'*(centered.^2);
    end
    x = exp(f.s(1,k)*nodes)/mf(1,k)-1;
    y = exp(f.s(2,k)*(f.rho(k)*nodes + ...
        sqrt(1-f.rho(k)^2)*nodes'))/mf(2,k)-1;
    qc(k) = sum(sum((weights*weights').*(x.*y)));
end
means = exp(a).*prod(mf,2)';
out.var = [localUnion(q(1,:))*means(1)^2; ...
           localUnion(q(2,:))*means(2)^2];
out.cov = localUnion(qc)*prod(means);
out.noise = zeros(1,2);
for e = 1:2
    if strcmp(target,'population_marginal')
        out.noise(e) = weights'*exp(2*(ell(e)+f.sw(e)*nodes));
    elseif strcmp(target,'typical_person')
        out.noise(e) = exp(2*ell(e));
    elseif strcmp(target,'subject')
        out.noise(e) = exp(2*(ell(e)+person_scale(e)));
    else
        error('test:target','Unknown oracle target.');
    end
end
out.means = means; out.factor_q = q; out.factor_cross_q = qc;
end

function [nodes,weights] = localNormalQuadrature(n)
% Golub-Welsch for the standard-normal measure: Hermite recurrence has
% off-diagonal sqrt(k); no Statistics Toolbox, gamma code or production helper.
J = diag(sqrt(1:n-1),1)+diag(sqrt(1:n-1),-1);
[V,D] = eig(J);
[nodes,ix] = sort(diag(D));
weights = (V(1,ix).^2)';
weights = weights/sum(weights);
end

function components = localUnion(q)
% Six factor supports as bit sets: P=1, O=2, T=4.
supports = [1 2 4 3 5 6];
by_support = zeros(1,7);
for mask = 1:63
    covered = 0; term = 1;
    for a = 1:6
        if bitget(mask,a)
            covered = bitor(covered,supports(a));
            term = term*q(a);
        end
    end
    by_support(covered) = by_support(covered)+term;
end
components = by_support([1 2 4 3 5 6 7]);
end

function d = localProjected(ref,n,no,rule)
A = ref.var(1,:); B = ref.var(2,:); C = ref.cov;
A(7) = A(7)+ref.noise(1); B(7) = B(7)+ref.noise(2);
if strcmp(rule,'exact')
    overlap = min(n);
elseif strcmp(rule,'harmonic')
    overlap = mean(n);
else
    error('test:rule','Unknown oracle count rule.');
end
wA = [1 1/no 1/n(1) 1/no 1/n(1) 1/(n(1)*no) 1/(n(1)*no)];
wB = [1 1/no 1/n(2) 1/no 1/n(2) 1/(n(2)*no) 1/(n(2)*no)];
wt = overlap/prod(n);
wC = [1 1/no wt 1/no wt wt/no wt/no];
d = A.*wA+B.*wB-2*C.*wC;
end

function m = localMetrics(ref,n,no,reltype)
d = localProjected(ref,n,no,'exact');
[U,A,B] = localAllocation(d,reltype);
m.G = U/(U+A); m.D = U/(U+A+B);
m.SEMg = sqrt(A); m.SEMd = sqrt(A+B);
single = localProjected(ref,[1 1],1,'exact');
[U1,A1,B1] = localAllocation(single,reltype);
m.ICCg = U1/(U1+A1); m.ICCd = U1/(U1+A1+B1);
end

function [U,A,B] = localAllocation(d,reltype)
% Component order P,O,T,PO,PT,OT,POT+noise.
if reltype == 1
    U = d(1)+d(4); A = d(5)+d(7); B = d(3)+d(6);
elseif reltype == 2
    U = d(1)+d(5); A = d(4)+d(7); B = d(2)+d(6);
else
    U = d(1); A = d(4)+d(5)+d(7); B = d(2)+d(3)+d(6);
end
end

function v = localDirectAverageVariance(ref,n,no)
% Enumerate EVERY pair of observations in each event mean. The sharing mask
% supplies covariance from numerically integrated factor moments directly;
% no observed-scale components or inverse-count coefficient formulas enter.
average_cov = zeros(2);
cells = cell(1,2);
for e = 1:2
    [t,o] = ndgrid(1:n(e),1:no);
    cells{e} = [t(:) o(:)];
end
for e = 1:2
    for f = 1:2
        total = 0;
        if e == f, q = ref.factor_q(e,:); else, q = ref.factor_cross_q; end
        for i = 1:size(cells{e},1)
            for j = 1:size(cells{f},1)
                same_t = cells{e}(i,1) == cells{f}(j,1);
                same_o = cells{e}(i,2) == cells{f}(j,2);
                shared = [true same_o same_t same_o same_t same_o&&same_t];
                cv = ref.means(e)*ref.means(f)*(prod(1+q(shared))-1);
                if e == f && i == j, cv = cv+ref.noise(e); end
                total = total+cv;
            end
        end
        average_cov(e,f) = total/(size(cells{e},1)*size(cells{f},1));
    end
end
v = [1 -1]*average_cov*[1;-1];
end

function args = localArgs(f)
nd = 6;
rep = @(x) repmat(x,nd,1);
corid = repmat(reshape(eye(4),[1 4 4]),nd,1,1);
corid(:,1,2) = f.rho(1); corid(:,2,1) = f.rho(1);
% Scale/location correlations are valid and deliberately present; they do not
% enter the LS marginal observation variance or the mean-component conversion.
corid(:,1,3) = .12; corid(:,3,1) = .12;
corid(:,2,4) = -.10; corid(:,4,2) = -.10;
args = {'b',rep(f.b),'b_sigma',rep(f.ell), ...
    'b_dim',rep(reshape(f.bd,1,[])), 'b_sigma_dim',rep(reshape(f.bs,1,[])), ...
    'sd_id',rep([f.s(:,1)' f.sw]), 'sd_occ',rep(f.s(:,2)'), ...
    'sd_trl',rep(f.s(:,3)'), 'sd_oid',rep(f.s(:,4)'), ...
    'sd_tid',rep(f.s(:,5)'), 'sd_to',rep(f.s(:,6)'), ...
    'cor_id',corid,'cor_o',rep(f.rho(2)),'cor_t',rep(f.rho(3)), ...
    'cor_po',rep(f.rho(4)),'cor_pt',rep(f.rho(5)),'cor_ot',rep(f.rho(6)), ...
    'ndim',2,'CI',.95};
end
