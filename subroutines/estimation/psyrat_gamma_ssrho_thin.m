function sel = psyrat_gamma_ssrho_thin(saved, count)
%PSYRAT_GAMMA_SSRHO_THIN Saved iterations kept for stage 2 of Gamma design 21.
%
%   sel = psyrat_gamma_ssrho_thin(saved, count)
%
%Returns the indices of `count` equally spaced saved iterations of one
%chain, the first and the last included. The frozen specification keeps 32
%per chain on the first attempt and 64 on the retry.
%
%The positions are 1 + k*(saved-1)/(count-1) for k = 0..count-1, rounded
%down, with the last one set to `saved`. The arithmetic is done in the same
%order as the reference implementation (multiply by the step, add one, then
%round down), so both select the same iterations in every case, including
%the ones where a position falls on a whole number.
%
%Inputs
% saved - number of saved iterations in the chain (integer >= count).
% count - number of iterations to keep (integer >= 2).
%
%Output
% sel   - 1-by-count increasing integer indices into the saved iterations.

% SPDX-License-Identifier: GPL-3.0-or-later

if ~(isscalar(saved) && isscalar(count) && saved == fix(saved) && count == fix(count) ...
        && count >= 2 && saved >= count)
    error('psyrat_gamma_ssrho:thinInput', ...
        ['Gamma design 21 keeps %d saved iterations per chain for its second stage, '...
        'so each chain needs at least that many saved iterations (found %d).'], count, saved);
end
step = (saved - 1) / (count - 1);
pos = (0:count - 1) * step;
pos = pos + 1;
pos(end) = saved;
sel = floor(pos);
if numel(unique(sel)) ~= count
    error('psyrat_gamma_ssrho:thinInput', ...
        'The thinning rule did not return %d distinct saved iterations out of %d.', count, saved);
end
end
