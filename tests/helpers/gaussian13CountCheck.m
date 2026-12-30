function gaussian13CountCheck(o, z, counts, direct, summary)
% Independent one-dimensional, nonconcurrent typical-person calculation.
% Direct and summary must both use these original draws, grid and counts.
% No lower limit on the distance between two correctly weighted surfaces.
check = @(ok,msg) assert(ok,'criteria:gaussian13',msg);
check(valid(z) && isrow(z) && ~isempty(z) && all(diff(z)>0),'Invalid moderator grid.');
check(valid(counts) && isrow(counts) && ismember(numel(counts),[1 2]) && ...
    all(counts>=1 & counts==fix(counts)), 'Invalid score lengths.');
check(isequal(direct.obs,counts) && isequal(direct.z1,z) && ...
    isequal(direct.ci,.95) && isequal(direct.ndim,1), 'Incorrect direct projection.');
if nargin == 5
    ev = counts;
    if isscalar(counts), ev = []; end
    st = summary.strata;
    check(isscalar(st) && isequal(st.obs_ev,ev) && isequal(st.obs,round(mean(counts))) ...
        && isequal(st.z1,z) && isequal(summary.ci,.95), 'Incorrect summary projection.');
end
if isscalar(counts), counts = [counts counts]; end

B = cell2mat(o.b_sigma{1});
L = cell2mat(o.b_sigma_dim{1});
P = cell2mat(o.id_varcov{1});
T = cell2mat(o.trl_varcov{1});
n = size(B,1);
check(n>0 && valid(B) && valid(L) && isequal(size(B),[n 2]) && ...
    isequal(size(L),[n 2]), 'Missing or misaligned residual draws.');
for m = {P,T}
    C = m{1};
    check(valid(C) && isequal(size(C),[n 2 2]) && ...
        isequal(C(:,1,2),C(:,2,1)), 'Invalid covariance draws.');
end

% Project with [1 -1]. Each trial contributes the square of its event
% weight. Splitting the trial covariance across the two event terms gives
% -C12*(1/n1 + 1/n2), including when the fitted covariance is nonzero.
signal = P(:,1,1) - P(:,1,2) + P(:,2,2) - P(:,2,1);
err = zeros(n,numel(z));
trial = zeros(n,1);
for e = 1:2
    weight = 1/counts(e);
    mass = sum(repmat(weight^2,1,counts(e)));
    err = err + mass * exp(2*(B(:,e) + L(:,e)*z));
    trial = trial + mass * (T(:,e,e) - T(:,e,3-e));
end
check(valid(signal) && valid(err) && valid(trial) && all(signal>=0) && ...
    all(err(:)>0), 'Invalid variance calculation.');
for name = {'G','D'}
    k = name{1};
    denominator = signal + err;
    if strcmp(k,'D'), denominator = denominator + trial; end
    values = signal ./ denominator;
    check(valid(denominator) && valid(values),'Nonfinite ratio.');
    sorted = sort(values,1);
    ref = [endpoint(sorted,.025); sum(values,1)/n; endpoint(sorted,.975)];
    compare(direct.(k),ref);
    if nargin == 5, compare(st.(k),ref); end
end
end

function v = endpoint(x,p)
% Linear interpolation at order-statistic plotting positions (i-.5)/n.
r = max(1,min(size(x,1),p*size(x,1)+.5));
v = x(floor(r),:) + (r-floor(r))*(x(ceil(r),:)-x(floor(r),:));
end

function compare(s,ref)
names = {'ll','pt','ul'};
for j = 1:3
    x = s.(names{j});
    assert(valid(x) && isequal(size(x),size(ref(j,:))) && ...
        all(abs(x-ref(j,:))<=1e-12), 'criteria:gaussian13', ...
        'Wrong, missing or nonfinite same-draw %s.',names{j});
end
end

function ok = valid(x)
ok = isa(x,'double') && isreal(x) && all(isfinite(x(:)));
end
