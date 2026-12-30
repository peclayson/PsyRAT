function [data, cols, widths] = psyrat_splits_coef_rows(summ, L)
%Flatten a nonparallel data-splits summary into reliability-coefficient rows.
%
% [data, cols, widths] = psyrat_splits_coef_rows(summ, L)
%
%Single source of truth for the data-splits coefficient table: one row per
%stratum x reported coefficient. Used by BOTH the splits results viewer
%(psyrat_startview_splits) and the headless report (psyrat_report's
%local_splits_tables), so the on-screen table, the GUI export, and the headless
%export are identical by construction.
%
%Dependability D and generalizability G are each [ll pt ul]. In case23, G and the
%relative SEM carry the bound labels when all split counts are equal or a count
%was entered, and conventional labels otherwise. Case24 uses explicit
%conventional-relative labels, reference counts, actual count ranges and a
%score-design explanation.
%
%Input
% summ - the struct returned by psyrat_splits_summary (per-stratum .coef array).
% L    - the analysis-unit label struct from psyrat_unitlabels (its .units field
%        names the per-person count column 'n splits'/'n trials').
%
%Output
% data   - ncoef-by-12 case23 / ncoef-by-19 case24 rows (Stratum first), and
%          three more columns for the absolute SEM limits of a native case24
%          result that records the generalized pivotal interval.
% cols   - corresponding column header strings.
% widths - corresponding uitable column widths (GUI display only; the
%          headless caller ignores it).
%
%Example
% L = psyrat_unitlabels(REL.splits);
% [data,cols] = psyrat_splits_coef_rows(summ, L);
% T = cell2table(data,'VariableNames',matlab.lang.makeValidName(cols));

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

%preallocate (each stratum contributes numel(.coef) rows) rather than growing
ncoef = 0;
for s = 1:numel(summ.strata)
    ncoef = ncoef + numel(summ.strata(s).coef);
end
ismulti = strcmp(summ.analysis,'trt_splits');
show_sem_intervals = ismulti && isfield(summ.strata(1).design,'absolute_sem_interval_methods');
ncols = 12 + 7*ismulti + 3*show_sem_intervals;
data = cell(ncoef, ncols);
r = 0;
for s = 1:numel(summ.strata)
    st = summ.strata(s);
    for c = 1:numel(st.coef)
        k = st.coef(c);
        r = r + 1;
        data(r,1:12) = {
            char(string(st.label)), k.label, st.nsplit, st.nocc, ...
            round(k.D(2),3), round(k.D(1),3), round(k.D(3),3), ...
            round(k.G(2),3), round(k.G(1),3), round(k.G(3),3), ...
            round(k.SEM_abs(2),3), round(k.SEM_rel(2),3)};
        if ismulti
            d = st.design;
            data(r,13:19) = {d.mode,d.score_rule,...
                min(d.cell_split_counts),max(d.cell_split_counts),...
                min(d.person_occasion_counts),max(d.person_occasion_counts),...
                psyrat_splits_design_text(d)};
            if show_sem_intervals
                data(r,20:22) = {k.SEM_abs(1),k.SEM_abs(3),d.absolute_sem_interval_methods{c}};
            end
        end
    end
end
cols = {'Stratum','Coefficient',['n ' L.units],'n occasions',...
    'Dependability','D low','D high',...
    'Generalizability (lower bound)','G low','G high',...
    'SEM (abs)','SEM (rel, upper bound)'};
widths = {110 200 70 80 100 60 60 150 60 60 80 130};
if ~ismulti && ~summ.strata(1).coef(1).gbias
    cols{8} = 'Generalizability (conventional)';
    cols{12} = 'SEM (rel, conventional)';
    widths([8 12]) = {220 180};
end
if ismulti
    cols{3} = 'n splits (reference)';
    cols{4} = 'n occasions (reference)';
    cols{8} = 'Generalizability (conventional)';
    cols{12} = 'SEM (rel, conventional)';
    widths([3 4 8 12]) = {140 165 220 180};
    cols = [cols {'Design mode','Score rule','Observed splits per cell min',...
        'Observed splits per cell max','Available occasions per person min',...
        'Available occasions per person max','Design metadata'}];
    widths = [widths {190 380 200 200 260 260 240}];
    if show_sem_intervals
        cols = [cols {'Absolute SEM low','Absolute SEM high','Absolute SEM interval method'}];
        widths = [widths {130 130 240}];
    end
end

end
