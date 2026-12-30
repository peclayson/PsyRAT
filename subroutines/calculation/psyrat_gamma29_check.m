function active = psyrat_gamma29_check(summ)
%PSYRAT_GAMMA29_CHECK Refuse stale summaries before drawing or stacking.
% Old .psyrat fits can be summarized from REL.out. A standalone old summary
% loses the visit vector and grid flags and cannot be repaired from its
% rounded visit count. Recognize those even when dod_labels is missing.
%
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

active = isfield(summ,'gamma29');
if active && (~all(isfield(summ,{'ci','ndim','isgamma','isgamma_ls'})) || ...
        ~isequal(summ.isgamma,true) || ~isequal(summ.isgamma_ls,true) || ...
        ~isscalar(summ.ndim) || ~ismember(summ.ndim,[1 2]) || ...
        ~isstruct(summ.gamma29) || ~isscalar(summ.gamma29) || ...
        ~all(isfield(summ.gamma29,{'reltype','trial_source','visit_source','cells'})) || ...
        ~isscalar(summ.gamma29.reltype) || ~ismember(summ.gamma29.reltype,1:3))
    local_stale();
end
for s = 1:numel(summ.strata)
    st = summ.strata(s);
    if ~active
        four = isfield(st,'obs_ev') && numel(st.obs_ev) == 4;
        visits = isfield(st,'nocc') && ~isempty(st.nocc);
        gamma = (isfield(summ,'isgamma') && isequal(summ.isgamma,true)) || ...
            (isfield(summ,'isgamma_ls') && isequal(summ.isgamma_ls,true));
        if four && visits && gamma
            local_stale();
        end
        if isfield(st,'ssrel_table') && istable(st.ssrel_table) && ...
                all(ismember({'occs4','nu4_pt'},st.ssrel_table.Properties.VariableNames))
            local_stale();
        end
        continue
    end
    if ~all(isfield(st,{'obs_ev','nocc_ev','invalid_frac','n_draws', ...
            'gd_mean_status','sige_status','ssrel_table','dod_flags','sige_pt', ...
            'G','D','ICCg','ICCd','z1','z2'})) || ...
            ~isnumeric(st.n_draws) || ~isscalar(st.n_draws) || ~isreal(st.n_draws) || ...
            ~isfinite(st.n_draws) || st.n_draws < 1 || st.n_draws ~= fix(st.n_draws)
        local_stale();
    end
    dims = [1 numel(st.z1)];
    if summ.ndim == 2; dims = [numel(st.z1) numel(st.z2)]; end
    if ~local_fraction(st.invalid_frac,dims,st.n_draws) || ...
            ~isequal(size(st.sige_pt),dims) || any(~isnan(st.sige_pt(:)))
        local_stale();
    end
    % Check both coefficient grids before creating a figure, including the
    % omission counters used by its caption. A matching size alone cannot
    % distinguish an old finite curve from the selected projection.
    for key = {'G','D','ICCg','ICCd'}
        g = st.(key{1});
        for name = {'pt','ll','ul','n_excluded'}
            if ~isstruct(g) || ~isscalar(g) || ~isfield(g,name{1}) || ...
                    ~isnumeric(g.(name{1})) || ~isreal(g.(name{1})) || ...
                    ~isequal(size(g.(name{1})),dims)
                local_stale();
            end
        end
        e = g.n_excluded(:);
        if any(~isfinite(e) | e < 0 | e > st.n_draws | e ~= fix(e)) || ...
                (ismember(key{1},{'G','D'}) && any(e > round(st.invalid_frac(:)*st.n_draws)))
            local_stale();
        end
    end
    selection = struct('trials',st.obs_ev,'visits',st.nocc_ev, ...
        'reltype',summ.gamma29.reltype,'ci',summ.ci,'n_draws',st.n_draws);
    if ~isfield(st.G,'selection') || ~isequal(st.G.selection,selection) || ...
            ~isfield(st.D,'selection') || ~isequal(st.D.selection,selection)
        local_stale();
    end
    [held,why] = psyrat_gamma29_means(st.obs_ev,st.nocc_ev,[1 -1 -1 1]);
    if ~isequal(st.gd_mean_status,why) || ...
            (held && any(~isnan([st.G.pt(:); st.D.pt(:)])))
        local_stale();
    end
    t = st.ssrel_table;
    required = {'gd_mean_status','gd_mean_status_std','moment_status','reltype','n_draws', ...
        'invalid_frac','invalid_frac_std','n_floored','n_floored_occ'};
    if ~istable(t) || ~all(ismember(required,t.Properties.VariableNames)) || ...
            ~isequal(t.reltype,repmat(summ.gamma29.reltype,height(t),1)) || ...
            ~isequal(t.n_draws,repmat(st.n_draws,height(t),1)) || ...
            ~local_fraction(t.invalid_frac,[height(t) 1],st.n_draws) || ...
            ~local_fraction(t.invalid_frac_std,[height(t) 1],st.n_draws) || ...
            ~isequal(st.dod_flags,psyrat_dod_flag_counts(t,st.n_draws))
        local_stale();
    end
    % A pre-hold table pasted into a current summary must not restore any
    % response-scale means, including the personal nu and residual SDs.
    names = t.Properties.VariableNames;
    alwaysHeld = endsWith(names,{'_pt','_pt_std'}) & ~ismember(names, ...
        {'gen_pt','dep_pt','gen_pt_std','dep_pt_std','iccg_pt','iccd_pt'});
    if any(~isnan(t{:,alwaysHeld}),'all')
        local_stale();
    end
    actual = t{:,{'trls1','trls2','trls3','trls4','occs1','occs2','occs3','occs4'}};
    projected = t{:,{'trls1_std','trls2_std','trls3_std','trls4_std', ...
        'occs1_std','occs2_std','occs3_std','occs4_std'}};
    if ~isnumeric(actual) || ~isreal(actual) || any(~isfinite(actual) | actual < 0,'all') || ...
            ~isequal(t.n_floored,sum(actual(:,1:4) == 0,2)) || ...
            ~isequal(t.n_floored_occ,sum(actual(:,5:8) == 0,2))
        local_stale();
    end
    actual(actual == 0) = 1; % same zero-only substitution as the calculator
    unequal = any(actual(:,1:4) ~= actual(:,1),2) | any(actual(:,5:8) ~= actual(:,5),2);
    if any(projected ~= [st.obs_ev st.nocc_ev],'all') || ...
            any(t.gd_mean_status_std ~= why) || ...
            any(t.gd_mean_status(unequal) ~= "withheld (unequal counts)") || ...
            any(t.gd_mean_status(~unequal) ~= "matched counts") || ...
            any(~isnan([t.gen_pt(unequal); t.dep_pt(unequal)])) || ...
            (held && any(~isnan([t.gen_pt_std; t.dep_pt_std])))
        local_stale();
    end
end
end

function ok = local_fraction(x,dims,n)
% The underlying flag count must be a whole number of draws per row.
ok = isnumeric(x) && isreal(x) && isequal(size(x),dims) && ...
    all(isfinite(x(:)) & x(:) >= 0 & x(:) <= 1) && ...
    all(abs(x(:)*n - round(x(:)*n)) <= 4*eps(double(n)));
end

function local_stale()
error('dynrel:gamma29StaleSummary', ...
    ['Gamma 29 needs the ordered projection, validity flags and current ' ...
     'withholding rules. Reopen the original .psyrat fit or run ' ...
     'psyrat_dynrel_summary on REL again. No refit is needed.']);
end
