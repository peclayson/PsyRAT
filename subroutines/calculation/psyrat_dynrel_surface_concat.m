function T = psyrat_dynrel_surface_concat(summ)
%Flatten the dynamic-reliability surface of every stratum into one table.
%
% T = psyrat_dynrel_surface_concat(summ)
%
%One row per grid point of the standardized covariate(s), with G, D, their
%interval limits, and the ICCs. Used by the dynrel viewer
%(psyrat_startview_dynrel) and by psyrat_report, so that both write the same
%table (G203).
%
%Input
% summ - the struct returned by psyrat_dynrel_summary.
%
%Output
% T - the table (stratum, z1[, z2], trial and occasion counts, coefficients).

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.

strata = summ.strata;
ndim = summ.ndim;

% G and D are structs with ll/pt/ul over the grid; ICCg/ICCd point estimates.
% 1D -> ngrid rows; 2D -> ngrid^2 rows with z1 outer, z2 inner, matching the
% surface arrays (rows index z1, columns index z2 -- psyrat_rel_dynrel). Two-facet
% variants (non-empty stratum nocc) also record the occasion n' as a column: the
% G(z)/D(z) values depend on it, so without it a saved surface table could not be
% interpreted from its own columns (the estimand note alone carries it otherwise).
% The gamma difference variant, and since G148 the Gaussian non-concurrent
% difference variant when a pair is resolved, computes its surface at PER-EVENT n' (st.obs_ev),
% which for an unbalanced design (the reference ERP design is 49 error vs 341
% correct trials) is the only honest annotation: the scalar st.obs is their mean
% and names a count neither event has. Emit the two exact counts INSTEAD of the
% scalar there, so the saved table stays interpretable from its own columns --
% the same rationale as the occasion column above.
hasocc = ~isempty(strata) && ~isempty(strata(1).nocc);
hasev  = ~isempty(strata) && isfield(strata,'obs_ev') && ...
    numel(strata(1).obs_ev) == 2;
%the DoD variants carry FOUR per-cell counts; itemize all four for the same
%reason the two-event pair is itemized
hasev4 = ~isempty(strata) && isfield(strata,'obs_ev') && ...
    numel(strata(1).obs_ev) == 4;
cols = {'Stratum','z1'};
if ndim == 2; cols = [cols, {'z2'}]; end
if hasev4
    cols = [cols, {'n trials cell 1','n trials cell 2',...
        'n trials cell 3','n trials cell 4'}];
elseif hasev
    cols = [cols, {'n trials event 1','n trials event 2'}];
else
    cols = [cols, {'n trials'}];
end
if isfield(summ,'gamma29')
    cols = [cols, {'n occasions cell 1','n occasions cell 2', ...
        'n occasions cell 3','n occasions cell 4'}];
elseif hasocc
    cols = [cols, {'n occasions'}];
end
cols = [cols, {'Generalizability','G low','G high',...
    'Dependability','D low','D high','ICC (rel)','ICC (abs)'}];
if isfield(summ,'gamma29')
    cols = [cols, {'gd_mean_status','invalid_frac','n_draws', ...
        'gen_n_excluded','dep_n_excluded','iccg_n_excluded','iccd_n_excluded'}];
end
if ~isempty(strata) && isfield(strata,'residual_covariance') && ~isempty(strata(1).residual_covariance)
    cols = [cols, {'Pooled residual covariance','Covariance low','Covariance high'}];
end

% Preallocate the cell (the DoD helper's idiom) rather than growing it row by
% row; a 2D ngrid=25 surface is 625 rows per stratum.
nrows = 0;
for s = 1:numel(strata)
    if ndim == 2
        nrows = nrows + numel(strata(s).z1) * numel(strata(s).z2);
    else
        nrows = nrows + numel(strata(s).z1);
    end
end
data = cell(nrows, numel(cols));
r = 0;
for s = 1:numel(strata)
    st = strata(s);
    z1 = st.z1(:);
    if ndim == 2
        z2 = st.z2(:);
        for a = 1:numel(z1)
            for c = 1:numel(z2)
                r = r + 1;
                data(r,:) = local_surface_row(st, hasocc, hasev, hasev4, ndim, z1(a), z2(c), a, c);
            end
        end
    else
        for a = 1:numel(z1)
            r = r + 1;
            data(r,:) = local_surface_row(st, hasocc, hasev, hasev4, ndim, z1(a), [], a, []);
        end
    end
end
% cell2table with makeValidName matches the splits helper's export idiom.
T = cell2table(data,'VariableNames',matlab.lang.makeValidName(cols));
end

function row = local_surface_row(st, hasocc, hasev, hasev4, ndim, z1v, z2v, a, c)
%One flattened dynamic-reliability surface row: identity/design columns then the
%G/D/ICC values at grid index (a) [1D] or (a,c) [2D]. Factoring this out keeps
%the 1D and 2D paths from duplicating the cell assembly and the round-to-4dp.
%hasev (gamma difference variant; Gaussian non-concurrent with a resolved pair) emits the two EXACT per-event n' the surface was
%computed at instead of the scalar st.obs, which is their mean; hasev4 (the DoD
%variants) emits all four per-cell counts for the same reason.
row = {char(string(st.label)), z1v};
if ndim == 2; row = [row, {z2v}]; end
if hasev4
    row = [row, {st.obs_ev(1), st.obs_ev(2), st.obs_ev(3), st.obs_ev(4)}];
elseif hasev
    row = [row, {st.obs_ev(1), st.obs_ev(2)}];
else
    row = [row, {st.obs}];
end
if isfield(st,'nocc_ev')
    row = [row, num2cell(st.nocc_ev)];
elseif hasocc
    row = [row, {st.nocc}];
end
if ndim == 2
    row = [row, {round(st.G.pt(a,c),4), round(st.G.ll(a,c),4), round(st.G.ul(a,c),4), ...
        round(st.D.pt(a,c),4), round(st.D.ll(a,c),4), round(st.D.ul(a,c),4), ...
        round(st.ICCg.pt(a,c),4), round(st.ICCd.pt(a,c),4)}];
else
    row = [row, {round(st.G.pt(a),4), round(st.G.ll(a),4), round(st.G.ul(a),4), ...
        round(st.D.pt(a),4), round(st.D.ll(a),4), round(st.D.ul(a),4), ...
        round(st.ICCg.pt(a),4), round(st.ICCd.pt(a),4)}];
end
if isfield(st,'nocc_ev')
    idx = a;
    if ndim == 2; idx = sub2ind(size(st.invalid_frac),a,c); end
    row = [row, {char(st.gd_mean_status),st.invalid_frac(idx),st.n_draws, ...
        st.G.n_excluded(idx),st.D.n_excluded(idx), ...
        st.ICCg.n_excluded(idx),st.ICCd.n_excluded(idx)}];
end
if isfield(st,'residual_covariance') && ~isempty(st.residual_covariance)
    cov = st.residual_covariance;
    idx = a;
    if ndim == 2; idx = sub2ind(size(cov.pt),a,c); end
    %Squared score units: keep four significant digits, not four decimals.
    row = [row, {round(cov.pt(idx),4,'significant'), round(cov.ll(idx),4,'significant'), ...
        round(cov.ul(idx),4,'significant')}];
end
end
