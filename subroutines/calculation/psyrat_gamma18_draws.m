function out = psyrat_gamma18_draws(p,z,obs,nocc,reltype)
% Per-draw population matrices at a fixed moderator, shared-shape Gamma 18.
% Rows remain in posterior order. The component columns are P,T,V,PT,PV,TV,R.
% R is the induced three-way mean interaction plus paired observation noise.
if numel(obs)==2 && obs(1)==obs(2); obs=obs(1); end
validateattributes(obs,{'numeric'},{'scalar','positive','finite','integer'});
validateattributes(nocc,{'numeric'},{'scalar','positive','finite','integer'});
obs=double(obs); nocc=double(nocc);
if max(obs,nocc)>=flintmax
    error('psyrat:pairedProjection','The projection count exceeds integer precision.');
end
validateattributes(reltype,{'numeric'},{'scalar','real','integer','>=',1,'<=',3});
for key={"b","b_dim","b_nu","b_nu_dim","rho_e"}
    value=p.(key{1});
    if ~isnumeric(value) || ~isreal(value) || ~ismatrix(value) || any(~isfinite(value(:)))
        error('psyrat:gamma18Draws','Expected finite real marginal parameters.');
    end
end
n = size(p.b,1);
if n==0 || ~isequal(size(p.b),[n 2]) || ~isequal(size(p.b_nu),[n 2]) || ...
        ~isequal(size(p.rho_e),[n 1]) || size(p.b_dim,1)~=n || ...
        any(abs(p.rho_e)>.95) || ~isreal(p.rho_e) || any(~isfinite(p.rho_e))
    error('psyrat:gamma18Draws','Expected aligned draws and a valid latent correlation.');
end
z = z(:);
if ~isnumeric(z) || ~isreal(z) || ~ismember(numel(z),[1 2]) || any(~isfinite(z))
    error('psyrat:gamma18Moderator','Supply one or two finite moderator values.');
end
if numel(z)==2; z = [z;prod(z)]; end
if size(p.b_dim,2)~=2*numel(z) || ~isequal(size(p.b_dim),size(p.b_nu_dim))
    error('psyrat:gamma18Moderator','Expected fitted slopes for the supplied moderator values.');
end
alpha = p.b + [p.b_dim(:,1:2:end)*z,p.b_dim(:,2:2:end)*z];
nu = exp(p.b_nu + [p.b_nu_dim(:,1:2:end)*z,p.b_nu_dim(:,2:2:end)*z]);
% The shared crossed converters take P,V,T,PV,PT,TV in that order.
sd = {p.sd_id,p.sd_occ,p.sd_trl,p.sd_oid,p.sd_tid,p.sd_to};
c = {p.cor_p,p.cor_o,p.cor_t,p.cor_po,p.cor_pt,p.cor_ot};
for j=1:6
    if ~isequal(size(sd{j}),[n 2]) || ~isreal(sd{j}) || ...
            any(~isfinite(sd{j}(:)) | sd{j}(:)<0) || ~isequal(size(c{j}),[n 1]) || ...
            ~isreal(c{j}) || any(~isfinite(c{j}) | abs(c{j})>1)
        error('psyrat:gamma18Draws','Invalid or misaligned covariance block %d.',j);
    end
end
a = cellfun(@(x)x(:,1),sd,'UniformOutput',false);
b = cellfun(@(x)x(:,2),sd,'UniformOutput',false);
va = psyrat_gamma_varcomps_trt(alpha(:,1),a{:},nu(:,1));
vb = psyrat_gamma_varcomps_trt(alpha(:,2),b{:},nu(:,2));
logCov = zeros(size(p.rho_e));
for j=1:6
    logCov = logCov + c{j}.*a{j}.*b{j};
end
out.observation_cov = va.mu_bar.*vb.mu_bar.*exp(logCov).*psyrat_gamma_shared_unitcov(nu,p.rho_e);
cc = psyrat_gamma_crosscov_trt_rescor(alpha(:,1),a{:},alpha(:,2),b{:},c{:},out.observation_cov);
out.mean_three_way_cov = cc.cov_res;
diags = @(v)[v.sigma_p2 v.sigma_t2 v.sigma_o2 v.sigma_pt2 v.sigma_po2 v.sigma_ot2 v.sigma_res2];
out.var_A = diags(va);
out.var_B = diags(vb);
out.cov_AB = [cc.cov_p cc.cov_t cc.cov_o cc.cov_pt cc.cov_po cc.cov_ot cc.cov_res_e_obs];
out.var_difference = out.var_A + out.var_B - 2*out.cov_AB;
bound=sum(out.var_A+out.var_B+2*abs(out.cov_AB),2);
%The variance of an effect with an SD below about 1e-8 rounds to zero, its
%covariance does not. Allow each variance the rounding error of the mean square
%that it is computed from.
slack=@(v)64*eps(v.mu_bar.^2+v.total_var);
if any(~isfinite([out.var_A out.var_B out.cov_AB out.var_difference]),'all') || ...
        any(~isfinite(bound) | bound>realmax*(1-1e-12)) || ...
        any(out.var_difference<0,'all') || any(out.var_A<0 | out.var_B<0,'all') || ...
        any(abs(out.cov_AB)>sqrt(out.var_A+slack(va)).*sqrt(out.var_B+slack(vb))*(1+1e-12),'all')
    error('psyrat:gamma18Moments','The transformed component matrices are invalid.');
end
out.score_cov = sum(out.cov_AB./[1 obs nocc obs nocc obs*nocc obs*nocc],2);
args = {'obs',obs,'nocc',nocc,'reltype',reltype,'CI',.95, ...
    'er_var',log([out.var_A(:,7) out.var_B(:,7)])/2,'er_cov',out.cov_AB(:,7)};
names = {'bp','bt','bo','bpi','bpo','boi'};
for j=1:6
    covariance = cat(3,[out.var_A(:,j) out.cov_AB(:,j)],[out.cov_AB(:,j) out.var_B(:,j)]);
    args(end+(1:2)) = {names{j},covariance}; %#ok<AGROW>
end
[gs,g] = psyrat_diffrel_trt(args{:},'est','gen');
[ds,d] = psyrat_diffrel_trt(args{:},'est','dep');
coefficients = [g.coeff d.coeff g.icc d.icc];
if any(~isfinite(coefficients) | coefficients<0 | coefficients>1,'all') || ...
        psyrat_admissibility_hasneg([gs.admissibility ds.admissibility])
    error('psyrat:gamma18Admissibility','Undefined or inadmissible paired coefficient.');
end
out.G = g.coeff; out.ICCg = g.icc;
out.D = d.coeff; out.ICCd = d.icc;
end
