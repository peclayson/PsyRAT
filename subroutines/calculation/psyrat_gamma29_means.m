function [withhold,reason] = psyrat_gamma29_means(trials,visits,cvec)
%PSYRAT_GAMMA29_MEANS Screen G/D means for ONE resolved Gamma 29 score.
% Only called by the two-facet Gamma location-scale DoD reporting path.
% The unscaled ICCs and the quantiles have separate targets.
%
% Harmonic scaling of A gives (c./n)' A c. A common n on the nonzero
% weights preserves nonnegativity of PSD quadratic forms. Otherwise c./n
% and c are not proportional, and a rank-one A = a*a' can make the two
% projections have opposite signs. Check each facet, even when the products
% agree. The six positive-denominator poles were demonstrated at trials
% [12 15 10 13] and two visits. Other unequal counts are withheld for the
% signed-weight risk, without claiming that example proves every pole.
%
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if ~isnumeric(cvec) || ~isreal(cvec) || numel(cvec) ~= 4 || any(~isfinite(cvec(:)))
    error('varargin:cvec','Supply four finite contrast weights.');
end
if ~isnumeric(trials) || ~isnumeric(visits) || ~isreal(trials) || ~isreal(visits) || ...
        numel(trials) ~= 4 || numel(visits) ~= 4 || ...
        any(~isfinite(trials(:)) | trials(:) <= 0) || ...
        any(~isfinite(visits(:)) | visits(:) <= 0)
    error('varargin:n','Supply four finite positive counts for each facet.');
end
active = cvec(:) ~= 0;
withhold = numel(unique(trials(active))) > 1 || numel(unique(visits(active))) > 1;
if withhold
    reason = "withheld (unequal counts)";
else
    reason = "matched counts";
end
end
