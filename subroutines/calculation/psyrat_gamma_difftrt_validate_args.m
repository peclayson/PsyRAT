function psyrat_gamma_difftrt_validate_args(args)
%Strict draw alignment for new gamma two-facet difference calculators.
%One common retained draw index must underlie every parameter array; implicit
%scalar-row expansion would otherwise create an incoherent posterior.
ndim = psyrat_req(args,'ndim','Please input ndim.');
if ~isnumeric(ndim) || ~isscalar(ndim) || ~any(ndim == [1 2])
    error('varargin:ndim','ndim must be1 or2.');
end
ci = psyrat_req(args,'CI','Please input CI.');
if ~isnumeric(ci) || ~isscalar(ci) || ~isfinite(ci) || ci <= 0 || ci > 1
    error('varargin:ci','CI must be finite in (0,1].');
end
b = psyrat_req(args,'b','Please input b.');
n = size(b,1);
if n < 1
    error('varargin:draws','At least one aligned posterior draw is required.');
end
fields = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id',...
    'sd_trl','sd_occ','sd_tid','sd_oid','sd_to',...
    'cor_t','cor_o','cor_pt','cor_po','cor_ot'};
for k = 1:numel(fields)
    f = fields{k};
    x = psyrat_req(args,f,['Please input ' f '.']);
    if ~isnumeric(x) || ~isreal(x) || size(x,1) ~= n || any(~isfinite(x(:)))
        error('varargin:draws','%s must have %d finite aligned draw rows.',f,n);
    end
    if startsWith(f,'sd_') && any(x(:) < 0)
        error('varargin:draws','%s contains a negative standard deviation.',f);
    end
end
corid = psyrat_req(args,'cor_id','Please input cor_id.');
if size(corid,2) ~= 4 || size(corid,3) ~= 4
    error('varargin:draws','cor_id must have shape draws x 4 x 4.');
end
for k = 1:n
    a = squeeze(corid(k,:,:));
    if max(abs(a-a'),[],'all') > 1e-10 || max(abs(diag(a)-1)) > 1e-10 || ...
            min(eig(a)) < -1e-10
        error('varargin:draws','Each cor_id draw must be a positive semidefinite correlation matrix.');
    end
end
for f = {'cor_t','cor_o','cor_pt','cor_po','cor_ot'}
    x = psyrat_req(args,f{1},['Please input ' f{1} '.']);
    if size(x,2) ~= 1 || any(abs(x(:)) > 1)
        error('varargin:draws','%s must be one valid correlation per draw.',f{1});
    end
end
for f = {'er_ss1','er_ss2'}
    x = psyrat_opt(args,f{1},[]);
    if ~isempty(x) && (~isnumeric(x) || ~isreal(x) || size(x,1) ~= n || any(~isfinite(x(:))))
        error('varargin:draws','%s must have finite aligned draw rows.',f{1});
    end
end
end
