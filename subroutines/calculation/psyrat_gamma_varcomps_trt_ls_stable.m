function vc = psyrat_gamma_varcomps_trt_ls_stable(alpha,sp,so,st,spo,spt,sot,lsig,ssd)
%Stable observed-scale gamma LS moments used by new dynamic designs15/16.
%Same estimand and field contract as psyrat_gamma_varcomps_trt_ls. Expm1
%products retain small components; R+observation avoids subtracting large
%main-effect variances to recover a tiny residual. Existing designs unchanged.
if nargin < 9; ssd = 0; end
vc = psyrat_gamma_varcomps_trt_ls(alpha,sp,so,st,spo,spt,sot,lsig,ssd);
grow = ones(size(vc.mu_bar));
v = [sp(:).^2.*grow,so(:).^2.*grow,st(:).^2.*grow,...
    spo(:).^2.*grow,spt(:).^2.*grow,sot(:).^2.*grow];
a = alpha(:).*grow;
B = exp(2*a+sum(v,2)); q = expm1(v);
vc.sigma_p2 = B.*q(:,1); vc.sigma_o2 = B.*q(:,2); vc.sigma_t2 = B.*q(:,3);
vc.sigma_po2 = B.*(q(:,1).*q(:,2)+exp(v(:,1)+v(:,2)).*q(:,4));
vc.sigma_pt2 = B.*(q(:,1).*q(:,3)+exp(v(:,1)+v(:,3)).*q(:,5));
vc.sigma_ot2 = B.*(q(:,2).*q(:,3)+exp(v(:,2)+v(:,3)).*q(:,6));
vc.var_mu = B.*expm1(sum(v,2));
vc.total_var = vc.var_mu+vc.e_cond_var;
vc.sigma_res2 = psyrat_gamma_mean_remainder_trt(alpha,sp,so,st,spo,spt,sot)+vc.e_cond_var;
end
