function txt = psyrat_gamma20_notice(rel)
%psyrat_gamma20_notice - Say that results of gamma analysis 20 are not to be reported
%
%txt = psyrat_gamma20_notice(rel)
%
%Purpose:
% One text for the main window, the figure and the header of every export of gamma
% analysis 20 (subject-level test-retest reliability of a dynamic difference score
% with paired events), so that the three cannot differ. In nine simulated data sets
% with two occasions every fit had divergent transitions, and dependability for
% participants came out .24 to .45 too low. No completed external reference fit
% exists (manual, Section 5.4).
%
%Input:
% rel - a fitted result (psyrat_data.rel)
%
%Output:
% txt - the notice, or '' for every other design
%
% See also PSYRAT_PROVENANCE_LINES, PSYRAT_GAMMA_TWOFACET_RESTRICTION.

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

txt = '';
if isstruct(rel) && isfield(rel,'family') && strcmpi(strtrim(char(string(rel.family))),'gamma') && ...
        isfield(rel,'analysis') && strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt_rescor')
    txt = ['Design maturity: DEVELOPMENT-ONLY (gamma analysis 20). Do not report these ' ...
        'results. With two occasions, D for participants came out far too low in simulated ' ...
        'data, and no completed external reference fit exists for this design.'];
end
end
