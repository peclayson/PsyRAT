function [priors,REL] = psyrat_gamma_prior_centers(priors,REL,scores,event,names,fit)
%Prior centers of the intercepts of one fitted Gamma program (analyses 1 to 14,
%17, 18 and 25 to 27).
%
% [priors,REL] = psyrat_gamma_prior_centers(priors,REL,scores,event,names,fit)
%
% Inputs
%   priors  the priors of the run
%   REL     REL.priors holds what was asked for: a number, or [] for a center
%           that is taken from the scores (the default)
%   scores  the scores that this program is fitted to (for events from the same
%           trials: the pairs)
%   event   the label of each score, [] when the program has one intercept
%   names   the labels in the order of the program's intercepts
%   fit     name of the fitted group, for the record
%
% Outputs
%   priors  gamma.mu_center and gamma.sigma_center as numbers, one per intercept
%   REL     REL.gamma_prior_centers has one more row: fit, names, mu, log_sigma
%
% Why. The intercept of an event is the log of its expected score when every random
% effect is zero (and the moderators are at their means), so a fixed center ties the
% prior to the unit of the scores. With few occasions a center far from the
% scores is taken up by the occasion effects, and G and D fall with it. The rule
% is the one of analyses 15 and 16 (psyrat_gamma_difftrt_centers): the log of the
% mean of the event's scores in the fitted group, and for the log residual SD that
% value plus 0.5*(log(2) - nu_center). The prior of an event or group is therefore
% not affected by what else is in the file. REL.priors keeps the [], so a saved
% run configuration takes the centers from the scores it is applied to.
%
% A center is a location for the prior and not an estimate: the log of the mean
% score lies above the intercept by about half the variance of the random effects.
% The numbers are rounded as the program prints them, so the record holds the
% numbers that CmdStan received.
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if ~strcmp(REL.family,'gamma'), return; end
if nargin < 4 || isempty(event), event = ones(numel(scores),1); names = 1; end
if nargin < 6, fit = 'none'; end
if isnumeric(names), names = num2cell(names); end
if ischar(names), names = {names}; end
names = cellstr(string(names(:)')); event = cellstr(string(event(:)));

asked = REL.priors.gamma;
for field = {'mu_center','sigma_center'}
    c = asked.(field{1});
    if ~isempty(c) && ~(isnumeric(c) && isscalar(c) && isfinite(c))
        error('psyrat:gammaPriorCenter',['priors.gamma.%s must be one number, which then serves ' ...
            'every event and group, or empty to take the center of each event from its scores.'],field{1});
    end
end
mu = zeros(1,numel(names));
for k = 1:numel(names)
    rows = strcmp(event,names{k});
    if ~any(rows), rows(:) = true; end %no score of this event in the group
    mu(k) = log(mean(double(scores(rows)),'omitnan'));
end
if ~isempty(asked.mu_center), mu(:) = asked.mu_center; end
log_sigma = mu + 0.5*(log(2) - asked.nu_center);
if ~isempty(asked.sigma_center), log_sigma(:) = asked.sigma_center; end
printed = @(v) str2double(compose('%g',v));
priors.gamma.mu_center = printed(mu);
priors.gamma.sigma_center = printed(log_sigma);

row = struct('fit',char(string(fit)),'names',{names},'mu',priors.gamma.mu_center, ...
    'log_sigma',priors.gamma.sigma_center);
if ~isfield(REL,'gamma_prior_centers'), REL.gamma_prior_centers = row([]); end
REL.gamma_prior_centers(end+1,1) = row;
end
