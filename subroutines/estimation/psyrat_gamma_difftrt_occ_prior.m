function [out,info] = psyrat_gamma_difftrt_occ_prior(gp,stan_in)
%Occasion-SD prior core of Gamma analyses 15/16 (owner ruling R1, 2026-11-16).
%
%  info = psyrat_gamma_difftrt_occ_prior(gp)
%     validates priors.gamma (GP) and describes the core: info.family
%     ('halfnormal' or 'halft3'), info.scale, info.stan (the Stan statement)
%     and info.label (text for provenance lines).
%  [stan_in,info] = psyrat_gamma_difftrt_occ_prior(gp,stan_in)
%     also replaces, in the cell array of Stan lines STAN_IN, the single line
%     `sd_occ ~ student_t(3, 0, <gp.sig_occ>);` written by the shared static
%     builder with the statement for the selected core.
%
%Why a separate file: the static builder also serves analysis 10 and must not
%change, so the 15/16 builder rewrites this one line after calling it. Both
%events share one statement because sd_occ is a vector<lower=0>[2]; on a
%lower-bounded parameter `normal(0, s)` is the half-normal up to a constant.
%The quartic tail lines of the 15/16 builder are not touched here.
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later
if ~isstruct(gp) || ~isscalar(gp) || ~isfield(gp,'dynamic_trt_occ_sd_family') || ...
        ~isfield(gp,'dynamic_trt_occ_sd_scale')
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.dynamic_trt_occ_sd_family and dynamic_trt_occ_sd_scale must both be supplied.');
end
family = gp.dynamic_trt_occ_sd_family;
if isstring(family) && isscalar(family), family = char(family); end
if ~ischar(family) || ~isrow(family) || ~any(strcmpi(family,{'halfnormal','halft3'}))
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.dynamic_trt_occ_sd_family must be ''halfnormal'' or ''halft3''.');
end
family = lower(family);
scale = gp.dynamic_trt_occ_sd_scale;
if ~isnumeric(scale) || ~isreal(scale) || ~isscalar(scale) || ~isfinite(scale) || scale <= 0
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.dynamic_trt_occ_sd_scale must be a finite positive scalar.');
end
switch family
    case 'halfnormal'
        statement = sprintf('sd_occ ~ normal(0, %g);',scale);
        label = sprintf('half-normal(0, %g)',scale);
    case 'halft3'
        %Same bytes as the static builder's line when scale equals gp.sig_occ.
        statement = sprintf('sd_occ ~ student_t(3, 0, %g);',scale);
        label = sprintf('half-Student-t(3, 0, %g)',scale);
end
info = struct('family',family,'scale',scale,'stan',statement,'label',label);
if nargin < 2
    out = info;
    return;
end
old = sprintf('sd_occ ~ student_t(3, 0, %g);',gp.sig_occ);
ix = find(strcmp(stan_in,old));
if ~isscalar(ix)
    error('psyrat:gammaDiffTrtBuilder', ...
        'The static Gamma builder no longer emits exactly one occasion-SD prior line.');
end
stan_in{ix} = statement;
out = stan_in;
end
