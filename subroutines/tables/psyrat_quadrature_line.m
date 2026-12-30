function lines = psyrat_quadrature_line(strata)
%psyrat_quadrature_line - Say when a residual covariance missed its tolerance
%
%lines = psyrat_quadrature_line(strata)
%
%Purpose:
% The residual covariance of paired gamma difference scores in analyses 19 and 20
% is a numerical integral for each posterior draw. The summary counts the draws
% whose integral missed the tolerance, for the curve and for each participant. The
% curve gives one warning, and the participants gave none, so the exports of the
% viewer and of psyrat_report print this line when a count is above zero (G218).
%
%Input:
% strata - the strata of a dynamic-reliability summary (psyrat_dynrel_summary)
%
%Output:
% lines - {} when every integral met its tolerance or the design has none; one
%  line otherwise
%
% See also PSYRAT_DYNREL_SUMMARY, PSYRAT_REPORT.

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

lines = {};
curve = 0; draws = 0; participants = 0;
for s = 1:numel(strata)
    if isfield(strata,'rescov_diag') && ~isempty(strata(s).rescov_diag)
        curve = curve + strata(s).rescov_diag.n;
    end
    if isfield(strata,'quaddiag') && ~isempty(strata(s).quaddiag)
        n = strata(s).quaddiag.quad_unconverged_n;
        draws = draws + sum(n);
        participants = participants + nnz(n > 0);
    end
end
if curve + draws > 0
    lines = {sprintf(['Residual covariance: the numerical integral missed its tolerance in %d posterior ' ...
        'draws of the curve and in %d draws of %d participants. Those values are less exact.'], ...
        curve,draws,participants)};
end
end
