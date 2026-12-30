function [pooled, conditional] = psyrat_gamma17_rescov(alpha,nu,sp,st,corP,corT,rho)
% Observed-score residual covariance for the shared-shape paired Gamma model.
% All inputs are per draw. The two columns refer to the two events.
q = psyrat_gamma_shared_unitcov(nu,rho);
p = corP(:).*prod(sp,2);
t = corT(:).*prod(st,2);
M = exp(sum(alpha + (sp.^2+st.^2)/2,2));
conditional = M.*exp(p+t).*q;
pooled = conditional + M.*expm1(p).*expm1(t);
end
