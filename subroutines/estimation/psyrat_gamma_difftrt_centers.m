function centers = psyrat_gamma_difftrt_centers(meas,event1,event2,gp)
%Data-derived intercept prior centers for the Gamma location-scale two-facet
%dynamic difference designs (analyses 15/16 only; owner ruling R2, 2026-11-16).
%
% centers = psyrat_gamma_difftrt_centers(meas,event1,event2,gp)
%
% Inputs
%   meas    single-trial scores of ONE fitted stratum (strictly positive)
%   event1  logical, true for the rows of the first event
%   event2  logical, true for the rows of the second event
%   gp      priors.gamma (nu_center is read; mu_center and sigma_center
%           are compared with their defaults to announce that they are ignored;
%           the optional, development-only dynamic_trt_fixed_centers replaces
%           the data-derived centers, see the block after they are computed)
%
% Output
%   centers.mu         2-by-1, log of each event's sample mean: the center of
%                      the prior on that event's log-mean intercept
%   centers.log_sigma  2-by-1, centers.mu + 0.5*(log(2) - gp.nu_center): the
%                      center of the prior on that event's log residual-SD
%                      intercept (the reference dispersion, nu = 18 by default)
%
% Why. The earlier fixed centers (log 5.5 and log 5.5 + 0.5*log(2/18)) made the
% prior, and with two occasions the posterior, depend on the measurement units:
% a center far from the data is absorbed by the occasion effects and inflates
% the occasion SD. The convention here is the one analyses 19/20 already use
% (psyrat_computevarcomp, "DATA-DERIVED CENTRING"): the mean is taken over the
% rows of the stratum, so participants with more trials weigh more.
%
% These are prior CENTERS, not offsets. The coefficients b and b_sigma that the
% program reports stay on the absolute log scale, so nothing adds these values
% back after the fit. That is the reason for names that differ from the
% mu_offset and log_sigma_offset of analyses 19/20.
%
% Precision. The bundled data writer (mstan.rdump) prints a non-integer double
% with seven significant digits. The values returned here are rounded the same
% way, so the value stored with the result is the value CmdStan received.
%
% A center is a location for the prior, not an estimate of the intercept. It
% differs from the log-mean intercept by about half the variance of the log-mean
% random effects (positive), by a term from unequal trial counts (either sign),
% and, when strata are fitted separately, by the moderator effect at the
% stratum's mean moderator value (moderators are standardized over the whole
% sample). The log residual-SD center also assumes the reference dispersion; when
% the data's coefficient of variation differs from sqrt(2/nu), that center can
% sit more than one prior SD from the estimate, which the data then override
% because the residual-SD intercept is well identified.
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

id = 'varargin:gammaDiffTrtCenter';
if ~isnumeric(meas) || ~isreal(meas) || ~isvector(meas)
    error(id,'Scores must be a real numeric vector.');
end
meas = double(meas(:));
rows = {event1,event2};
for e = 1:2
    if ~(islogical(rows{e}) || isnumeric(rows{e})) || ~isvector(rows{e}) || ...
            numel(rows{e}) ~= numel(meas) || ~all(rows{e}(:) == 0 | rows{e}(:) == 1)
        error(id,'Event indicator %d must be a 0/1 vector with one entry per score.',e);
    end
    rows{e} = logical(rows{e}(:));
end
if any(rows{1} & rows{2})
    error(id,'A score cannot belong to both events.');
end
if ~isstruct(gp) || ~isscalar(gp) || ~isfield(gp,'nu_center') || ...
        ~isnumeric(gp.nu_center) || ~isreal(gp.nu_center) || ...
        ~isscalar(gp.nu_center) || ~isfinite(gp.nu_center)
    error(id,'priors.gamma.nu_center must be a finite real scalar.');
end

%log of each event's sample mean
mu = zeros(2,1);
for e = 1:2
    y = meas(rows{e});
    if isempty(y) || ~all(isfinite(y)) || any(y <= 0)
        error(id,['Gamma analyses 15/16 center their intercept priors on the log of each ' ...
            'event''s sample mean, so event %d needs at least one score and every score ' ...
            'must be finite and greater than zero.'],e);
    end
    mu(e) = log(mean(y));
end
%reference dispersion: sigma = mean*sqrt(2/nu) at nu = exp(nu_center)
log_sigma = mu + 0.5*(log(2) - double(gp.nu_center));
if ~all(isfinite([mu; log_sigma]))
    error(id,'A data-derived intercept prior center is not finite.');
end

%DEVELOPMENT-ONLY INPUT (release specification, section 3.1, item 8; used by
%the calibration stage, whose arms "use fixed intercept prior centers
%supplied as data", section 5). When priors.gamma.dynamic_trt_fixed_centers
%holds four finite numbers, [event-1 log mean, event-2 log mean, event-1 log
%residual SD, event-2 log residual SD], they replace the two data-derived
%centers above (the scores are still checked above). The field is not in
%psyrat_default_priors, so a default run never reaches this block and its
%Stan data are unchanged. The interactive path refuses the field before any
%fit (psyrat_gamma_difftrt_prefit), the fitted priors carry it (REL.priors),
%and the qualification record lists it among the reasons such a result
%cannot show a validated label (psyrat_gamma_difftrt_finalize).
if isfield(gp,'dynamic_trt_fixed_centers') && ~isempty(gp.dynamic_trt_fixed_centers)
    fixed = gp.dynamic_trt_fixed_centers;
    if ~(isnumeric(fixed) && isreal(fixed) && numel(fixed) == 4 && all(isfinite(fixed(:))))
        error(id,['priors.gamma.dynamic_trt_fixed_centers must hold four finite real ' ...
            'numbers: the two log-mean centers, then the two log residual-SD centers.']);
    end
    fixed = double(fixed(:));
    mu = fixed(1:2);
    log_sigma = fixed(3:4);
end

%the fixed-center fields are not read by these analyses; say so when changed
defaults = psyrat_default_priors();
changed = {};
for name = {'mu_center','sigma_center'}
    if isfield(gp,name{1}) && ~isequal(gp.(name{1}),defaults.gamma.(name{1}))
        changed{end+1} = ['priors.gamma.' name{1}]; %#ok<AGROW>
    end
end
if ~isempty(changed)
    warning('psyrat:gammaDiffTrtCentersIgnored', ...
        ['Not used by Gamma analyses 15/16: %s. Their intercept prior centers are ' ...
        'derived from the data (log of each event''s sample mean); see ' ...
        'documentation/priors_and_sensitivity.md.'],strjoin(changed,' and '));
end

centers = struct('mu',local_as_written(mu),'log_sigma',local_as_written(log_sigma));
end

function v = local_as_written(v)
%Round each value as mstan.rdump writes it: '%d' applied to a non-integer
%double prints in '%e' form (seven significant digits).
for k = 1:numel(v)
    v(k) = str2double(sprintf('%d',v(k)));
end
end
