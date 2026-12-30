function [gen,dep,draws] = psyrat_ssrel_diffdynrel_trt_gamma_ls(varargin)
%Subject-specific gamma LS two-facet dynamic difference (analysis16).
%Population mean components are evaluated at each person's own z. The pooled
%residual is population highest-order mean remainder plus that person's fitted
%observation variance. Cross-event highest-order mean covariance is retained;
%observation covariance is exactly zero. Trial averaging uses exact overlap of
%nested ordinal trial sets; the same occasion count applies to both events.
%Inputs match psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls except that rho and
%mu_ss1/2 are neither needed nor accepted. No dependence stage or cut posterior
%is involved. surface_target is not an input: changing the reference surface
%must not alter a participant's own coefficient.
%Optional third output: the per-draw seam, which is the fourth output of
%psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls (see its header), passed through
%unchanged. It is requested only when this function is called with three outputs.
if mod(numel(varargin),2)
    error('varargin:incomplete','Every input name must have a value.');
end
psyrat_gamma_difftrt_validate_args(varargin);
names = varargin(1:2:end);
for forbidden = {'rho','mu_ss1','mu_ss2','count_rule','surface_target'}
    if any(strcmpi(names,forbidden{1}))
        error('varargin:nonconcurrent','Input %s does not apply to this subject-specific design.',forbidden{1});
    end
end
people = psyrat_req(varargin,'idtable','Please input idtable.');
for f = {'trls1','trls2','id2','z1'}
    if ~ismember(f{1},people.Properties.VariableNames) || ...
            any(~isfinite(people.(f{1})))
        error('varargin:idtable','Subject table needs finite %s.',f{1});
    end
end
if any(people.trls1 < 1) || any(people.trls2 < 1) || ...
        any(people.id2 < 1 | people.id2 ~= round(people.id2))
    error('varargin:idtable','Subject trial counts and indices must be positive.');
end
if psyrat_req(varargin,'ndim','Please input ndim.') == 2 && ...
        (~ismember('z2',people.Properties.VariableNames) || any(~isfinite(people.z2)))
    error('varargin:idtable','A two-dimension subject table needs finite z2.');
end
occfields = ismember({'occs1','occs2'},people.Properties.VariableNames);
if any(occfields) && (~all(occfields) || ...
        any(~isfinite(people.occs1) | ~isfinite(people.occs2)) || ...
        any(people.occs1 < 1 | people.occs1 ~= people.occs2))
    error('varargin:occasions','Both events must use the same observed occasion set.');
end
b = psyrat_req(varargin,'b','Please input b.');
ss1 = psyrat_req(varargin,'er_ss1','Please input er_ss1.');
ss2 = psyrat_req(varargin,'er_ss2','Please input er_ss2.');
%rho=0 is an exact short circuit in the existing quadrature kernel. The
%location matrices are inert at zero dependence; zeros avoid a new extraction
%requirement for a quantity absent from this estimand.
if nargout > 2
    [gen,dep,~,draws] = psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls(varargin{:},...
        'rho',zeros(size(b,1),1),'mu_ss1',zeros(size(ss1)),...
        'mu_ss2',zeros(size(ss2)),'count_rule','nested_shared_trials');
else
    [gen,dep] = psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls(varargin{:},...
        'rho',zeros(size(b,1),1),'mu_ss1',zeros(size(ss1)),...
        'mu_ss2',zeros(size(ss2)),'count_rule','nested_shared_trials');
end
end
