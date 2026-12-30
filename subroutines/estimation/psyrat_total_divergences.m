function [known, complete, conflict, recorded] = psyrat_total_divergences(convdata, recorded)
%Read HMC divergent-transition counts from fit convergence tables.
%
%[known, complete, conflict] = psyrat_total_divergences(convdata, recorded)
%
%Input:
% convdata - the REL.out.conv.data field. It takes the same two shapes
%  psyrat_checkconv handles: a cell of per-fit convergence tables or a
%  single convergence table. The count is stored in header cell {1,4}.
% recorded - optional saved aggregate. Used alone only when tables are
%  absent or all have the old three-column layout with no count field.
%
%Output:
% known - the sum of validated counts, or NaN if none are available.
%  Kept as the first output for existing callers that need the subtotal.
% complete - true when known can be reported as the run total. Incomplete
%  results use known only as a lower bound, capped at flintmax if necessary.
% recorded - validated saved aggregate, possibly unconfirmed.
% conflict - a valid saved number disagrees with the complete table total
%  or is smaller than a known subtotal.
%
%Divergences are report-only. This total is surfaced to the user (console plus
%the results viewer via psyrat_convergence_notice) but never feeds the
%converged flag set by psyrat_checkconv.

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

if nargin < 2
    recorded = NaN;
end
recorded = local_valid_count(recorded);
known = NaN;
complete = false;
conflict = false;

if isequal(convdata,[]) || (iscell(convdata) && isempty(convdata))
    known = recorded;
    complete = ~isnan(known);
    return
end
if ~iscell(convdata) || ~ismatrix(convdata)
    return;
end

%An empty or malformed member of a collection is still an unknown fit.
%Keep it in the denominator even when the other tables are usable.
nested = cellfun(@(x) iscell(x) && ismatrix(x) && ...
    size(x,1) >= 2 && size(x,2) >= 3,convdata);
if isvector(convdata) || any(nested(:)) || all(cellfun(@iscell,convdata(:)))
    tables = convdata;
else
    tables = {convdata};
end
counts = nan(size(tables));
legacy = false(size(tables));
for k = 1:numel(tables)
    tbl = tables{k};
    if iscell(tbl) && ismatrix(tbl) && size(tbl,1) >= 2 && size(tbl,2) >= 3 && ...
            all(cellfun(@(s) (ischar(s) && isrow(s) && ~isempty(s)) || ...
            (isstring(s) && isscalar(s) && ~ismissing(s) && strlength(s) > 0),tbl(1,1:3)))
        legacy(k) = size(tbl,2) == 3;
        if size(tbl,2) >= 4
            counts(k) = local_valid_count(tbl{1,4});
        end
    end
end

if all(legacy(:))
    known = recorded;
    complete = ~isnan(known);
    return
end

valid = counts(~isnan(counts));
if isempty(valid)
    return
end
known = 0;
complete = numel(valid) == numel(tables);
for k = 1:numel(valid)
    if valid(k) > flintmax - known
        known = flintmax;
        complete = false;
        % Even an aggregate equal to this cap is smaller than the known sum.
        conflict = ~isnan(recorded);
        return
    end
    known = known + valid(k);
end
conflict = ~isnan(recorded) && (recorded < known || (complete && recorded ~= known));
complete = complete && ~conflict;
end

function count = local_valid_count(value)
count = NaN;
% Limit counts to exact consecutive integers in the reported numeric type.
if isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && ...
        value >= 0 && value == fix(value) && uint64(full(value)) <= uint64(flintmax)
    count = full(double(value));
end
end
