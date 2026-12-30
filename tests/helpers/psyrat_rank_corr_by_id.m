function [rho, nMatched] = psyrat_rank_corr_by_id(estIds, estValues, trueIds, trueValues)
%Spearman rank correlation between estimated and true per-participant values, matched BY ID.
%
%[rho, nMatched] = psyrat_rank_corr_by_id(estIds, estValues, trueIds, trueValues)
%
%Every estimated id must occur exactly once in trueIds (and the reverse is not required);
%otherwise the function errors, so a table with unknown or duplicated participants cannot
%pass. A caller that needs every participant checks the height of the table (nMatched).
%Ids may be cellstr, string, categorical or numeric. Matching by id, not by row position, is
%the point: comparing a table sorted differently from the truth, or sorting the two
%separately, would hide participants whose coefficients were swapped.
estIds = string(estIds(:)); trueIds = string(trueIds(:));
estValues = double(estValues(:)); trueValues = double(trueValues(:));
if numel(estIds) ~= numel(estValues) || numel(trueIds) ~= numel(trueValues)
    error('psyrat_rank_corr_by_id:size', 'Ids and values must have the same length.');
end
if numel(unique(estIds)) ~= numel(estIds) || numel(unique(trueIds)) ~= numel(trueIds)
    error('psyrat_rank_corr_by_id:duplicate', 'Duplicate participant ids.');
end
[found, loc] = ismember(estIds, trueIds);
if ~all(found)
    error('psyrat_rank_corr_by_id:unmatched', ...
        'Estimated ids not in the truth: %s', strjoin(estIds(~found), ', '));
end
a = localRanks(estValues);
b = localRanks(trueValues(loc));
a = a - mean(a); b = b - mean(b);
rho = (a' * b) / sqrt((a' * a) * (b' * b));
nMatched = numel(estIds);
end

function r = localRanks(x)
%Average ranks (ties share the mean rank).
[xs, order] = sort(x);
r = zeros(size(x)); n = numel(x); i = 1;
while i <= n
    j = i;
    while j < n && xs(j+1) == xs(i), j = j + 1; end
    r(order(i:j)) = (i + j) / 2;
    i = j + 1;
end
end
