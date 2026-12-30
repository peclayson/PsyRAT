function [ll,pt,ul] = psyrat_rel_with_point(kernel,stratum,varargin)
% Evaluate both the interval and the selected point at the same projection.
[ll,pt,ul] = kernel(varargin{:});
if ~isfield(stratum,'original_reml_point') || isempty(stratum.original_reml_point)
    return
end
p = stratum.original_reml_point;
if isequal(kernel,@psyrat_rel_sing)
    component = struct('bp',p.sig_u,'wp',hypot(p.sig_trl,p.sig_e),'i',p.sig_trl);
elseif isequal(kernel,@psyrat_rel_trt)
    component = struct('bp',p.sig_id,'bo',p.sig_occ,'bt',p.sig_trl,...
        'txp',p.sig_trlxid,'oxp',p.sig_occxid,'txo',p.sig_trlxocc,'err',p.sig_err);
else
    error('PsyRAT:coefficientPointKernel','Unsupported native coefficient kernel.');
end
for k = 1:2:numel(varargin)
    if isfield(component,varargin{k})
        varargin{k+1} = component.(varargin{k});
    end
end
[~,pt] = kernel(varargin{:});
end
