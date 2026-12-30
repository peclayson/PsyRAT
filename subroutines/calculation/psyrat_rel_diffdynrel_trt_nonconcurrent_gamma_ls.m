function [out,draws] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(varargin)
%Gamma LS dynamic two-event difference surface for analyses 15/16.
%Six shared latent factor blocks are retained, including their nonlinear
%observed-scale highest-order covariance. Observation errors are independent.
%This is the shared ordinal trial design, not static gamma10's independent
%trial resampling policy. At unequal event counts, exact nested-set overlap
%min(n1,n2)/(n1*n2) scales trial-indexed covariances. Both events share occasions.
%surface_target selects population_marginal (default): R + E[sigma_p^2],
%or typical_person: R + sigma_typ^2. R and all signal components stay population
%quantities. Inputs otherwise match psyrat_rel_diffdynrel_trt_gamma_ls.
%Optional second output: the per-draw seam of psyrat_rel_diffdynrel_trt_gamma_ls
%(see its header), passed through unchanged. It is requested from that function
%only when this function is called with two outputs.
if mod(numel(varargin),2)
    error('varargin:incomplete','Every input name must have a value.');
end
psyrat_gamma_difftrt_validate_args(varargin);
names = varargin(1:2:end);
if any(strcmpi(names,'rho')) || any(strcmpi(names,'count_rule'))
    error('varargin:nonconcurrent','This design fixes independent observation errors and exact shared-trial counts.');
end
target = psyrat_gamma_surface_target(psyrat_opt(varargin,'surface_target',[]));
if nargout > 1
    [out,draws] = psyrat_rel_diffdynrel_trt_gamma_ls(varargin{:},'count_rule','nested_shared_trials');
else
    out = psyrat_rel_diffdynrel_trt_gamma_ls(varargin{:},'count_rule','nested_shared_trials');
end
out.surface_target = target;
out.count_rule = 'nested_shared_trials';
out.observation_covariance = 0;
end
