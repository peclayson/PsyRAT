function txt = psyrat_splits_design_text(design)
%PSYRAT_SPLITS_DESIGN_TEXT The design of a splits result as text, for tables.
%
% txt = psyrat_splits_design_text(design)
%
%Returns the design metadata of one stratum (psyrat_splits_summary, analysis 24)
%as JSON for a table column or a header line. The participants' IDs are left out:
%these tables report group results and are often shared (G204, owner ruling
%2026-12-24). The position numbers stay. They follow the IDs of the stratum in
%the summary's order (design.person_ids), so users can match them to their data.
%
%Input
% design - summ.strata(k).design
%
%Output
% txt - char row with the JSON text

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
%

if isfield(design,'person_ids')
    design = rmfield(design,'person_ids');
end
txt = jsonencode(design);
end
