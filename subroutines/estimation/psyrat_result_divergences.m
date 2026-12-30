function [total, known, conflict, saved] = psyrat_result_divergences(rel)
%Resolve a saved divergence count for reporting without changing the result.
% A NaN total means unassessed. Any known count is a lower bound in that case.
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

total = NaN;
saved = NaN;
known = NaN;
conflict = false;
if ~isstruct(rel) || ~isscalar(rel) || ~isfield(rel,'out') || ...
        ~isstruct(rel.out) || ~isscalar(rel.out) || ~isfield(rel.out,'conv') || ...
        ~isstruct(rel.out.conv) || ~isscalar(rel.out.conv)
    return
end

% Native hmcSampler and REML do not expose divergent transitions.
if isfield(rel,'engine') && ...
        (ischar(rel.engine) || (isstring(rel.engine) && isscalar(rel.engine))) && ...
        any(strcmpi(rel.engine,{'hmc','fitlme'}))
    return
end

conv = rel.out.conv;
data = [];
recorded = NaN;
if isfield(conv,'data')
    data = conv.data;
end
if isfield(conv,'ndivergent')
    recorded = conv.ndivergent;
end
[known, complete, conflict, saved] = psyrat_total_divergences(data,recorded);
if complete
    total = known;
end
end
