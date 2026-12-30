function score = gamma29RecoveryScore(surface,tab,truth)
% Prospective CES target only. Population is evaluated at exactly zero.
% Individuals keep their own moderator and scale effects. Use standardized
% G exclusively, with a one-to-one permutation onto all planted IDs.
check = @(ok,msg) assert(ok,'criteria:gamma29',msg);
n = truth.n;
nt = 13*ones(1,4); no = 4*ones(1,4);
check(isscalar(n) && isfinite(n) && n==fix(n) && n>=2 && ...
    istable(tab) && height(tab)==n,'Incomplete panel.');
check(isequal(surface.z1,0) && isequal(surface.ndim,1) && ...
    isequal(surface.reltype,3) && isequal(surface.ci,.95) && ...
    isequal(surface.obs,nt) && isequal(surface.nocc,no) && ...
    isequal(truth.trials,nt) && isequal(truth.visits,no) && ...
    isequal(surface.gd_mean_status,"matched counts"),'Wrong recovery target.');
check(isequal(surface.n_draws,truth.draws) && isscalar(truth.draws) && ...
    truth.draws>0 && isfinite(truth.draws) && truth.draws==fix(truth.draws) && ...
    isequal(surface.invalid_frac,0) && isequal(surface.G.n_excluded,0) && ...
    isequal(tab.n_draws,repmat(truth.draws,n,1)) && ...
    isequal(tab.invalid_frac_std,zeros(n,1)) && isequal(tab.gen_n_excluded_std,zeros(n,1)), ...
    'Missing or flagged draws on matched target.');
check(isequal(tab.reltype,3*ones(n,1)) && ...
    isequal(tab.gd_mean_status_std,repmat("matched counts",n,1)), ...
    'Wrong participant selection.');
for k = 1:4
    check(isequal(tab.(sprintf('trls%d_std',k)),repmat(nt(k),n,1)) && ...
        isequal(tab.(sprintf('occs%d_std',k)),repmat(no(k),n,1)), ...
        'Wrong participant score lengths.');
end
check(idsOK(tab.id,n) && idsOK(truth.ids,n),'Missing or duplicate ID.');
[found,idx] = ismember(string(tab.id),string(truth.ids));
check(all(found) && isequal(tab.id2,idx) && column(tab.z1,n) && ...
    column(truth.z,n) && all(abs(tab.z1-truth.z(idx))<=1e-12), ...
    'Misaligned participant ID, effect column or moderator.');
check(coefficient(surface.G.pt,1) && coefficient(truth.population,1) && ...
    coefficient(surface.G.ll,1) && coefficient(surface.G.ul,1) && ...
    surface.G.ll<=surface.G.ul, 'Invalid population estimate, interval or truth.');
a = truth.people;
b = tab.gen_pt_std;
check(coefficient(a,n) && coefficient(b,n) && ...
    coefficient(tab.gen_ll_std,n) && coefficient(tab.gen_ul_std,n) && ...
    all(tab.gen_ll_std<=tab.gen_ul_std) && min(a)<max(a) && min(b)<max(b), ...
    'Invalid, incomplete or constant ranking inputs.');
x = centeredRanks(a(idx));
y = centeredRanks(b);
score.rho = dot(x,y)/sqrt(dot(x,x)*dot(y,y));
score.error = abs(surface.G.pt-truth.population);
score.passed = score.error<=.06 && score.rho>=.5;
end

function ok = column(x,n)
ok = isa(x,'double') && isreal(x) && isequal(size(x),[n 1]) && all(isfinite(x));
end

function ok = coefficient(x,n)
ok = column(x,n) && all(x>=0 & x<=1);
end

function ok = idsOK(ids,n)
ok = (iscellstr(ids) || isstring(ids)) && isequal(size(ids),[n 1]);
if ok
    ids = string(ids);
    ok = ~any(ismissing(ids)) && all(strlength(strip(ids))>0) && numel(unique(ids))==n;
end
end

function r = centeredRanks(x)
% Midranks without Statistics and Machine Learning Toolbox.
[~,~,groups] = unique(x);
counts = accumarray(groups,1);
mid = cumsum(counts) - (counts-1)/2;
r = mid(groups) - (numel(x)+1)/2;
end
