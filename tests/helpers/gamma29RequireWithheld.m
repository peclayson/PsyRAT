function gamma29RequireWithheld(atZero,st,n,draws)
% On this panel the actual and explicitly requested counts are identical
% and unequal in all rows. Require NaN points even when no draw was flagged.
nt = [12 15 10 13]; no = [2 2 2 2];
tab = st.ssrel_table;
held = "withheld (unequal counts)";
check = @(ok) assert(ok,'criteria:withholding','Wrong unequal-count reporting.');
check(height(tab)==n && isequal(tab.n_draws,repmat(draws,n,1)) && ...
    isequal(tab.reltype,repmat(3,n,1)) && isequal(tab.n_floored,zeros(n,1)) && ...
    isequal(tab.n_floored_occ,zeros(n,1)));
check(isequal(atZero.z1,0) && isequal(atZero.reltype,3) && ...
    isequal(atZero.obs,nt) && isequal(atZero.nocc,no) && ...
    isequal(st.obs_ev,nt) && isequal(st.nocc_ev,no) && isnan(st.obs));
for projection = {atZero,st}
    p = projection{1};
    check(isequal(p.gd_mean_status,held) && isequal(p.n_draws,draws));
    check(validFlags(p.invalid_frac,draws,size(p.z1)));
    for key = {'G','D'}
        a = p.(key{1});
        check(withheld(a.pt,a.ll,a.ul,a.n_excluded,p.invalid_frac,draws,size(p.z1)));
    end
end
for s = {'','_std'}
    suf = s{1};
    check(isequal(tab.(['gd_mean_status' suf]),repmat(held,n,1)));
    for j = 1:4
        check(isequal(tab.(sprintf('trls%d%s',j,suf)),repmat(nt(j),n,1)));
        check(isequal(tab.(sprintf('occs%d%s',j,suf)),repmat(no(j),n,1)));
    end
    flags = tab.(['invalid_frac' suf]);
    check(validFlags(flags,draws,[n 1]));
    for k = {'gen','dep'}
        field = @(name) tab.([k{1} '_' name suf]);
        check(withheld(field('pt'),field('ll'),field('ul'),field('n_excluded'), ...
            flags,draws,[n 1]));
    end
end
f = st.dod_flags;
check(f.recorded && f.flags_complete && f.n_evals==n*draws && ...
    f.n_invalid==sum(round(tab.invalid_frac*draws)) && ...
    f.n_invalid_std==sum(round(tab.invalid_frac_std*draws)));
for key = {'invalid_frac','gen_ll','gen_ul','dep_ll','dep_ul','gen_n_excluded','dep_n_excluded'}
    check(isequal(tab.(key{1}),tab.([key{1} '_std'])));
end
end

function ok = validFlags(f,n,sz)
ok = isreal(f) && isequal(size(f),sz) && all(f(:)>=0 & f(:)<=1) && ...
    all(abs(f(:)*n-round(f(:)*n))<=1e-12);
end

function ok = withheld(pt,lo,hi,excluded,flags,n,sz)
ok = isequal(size(pt),sz) && isequal(size(lo),sz) && isequal(size(hi),sz) && ...
    isequal(size(excluded),sz) && all(isnan(pt(:))) && ...
    isreal(lo) && isreal(hi) && all(isfinite(lo(:)) & isfinite(hi(:)) & lo(:)<=hi(:)) && ...
    all(excluded(:)>=0 & excluded(:)<n & excluded(:)==fix(excluded(:)) & ...
    excluded(:)<=round(flags(:)*n));
end
