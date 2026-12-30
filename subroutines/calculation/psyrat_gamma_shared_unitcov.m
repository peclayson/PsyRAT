function [q,nshape] = psyrat_gamma_shared_unitcov(nu,rho)
% Covariance of two unit-mean Gamma margins under a shared Gaussian copula.
% nshape counts the shapes whose quantiles were computed (used by a test).
shape = nu/2;
rho = rho(:);
if size(shape,2)~=2 || size(shape,1) ~= numel(rho) || any(~isfinite(rho) | abs(rho)>=1) || ...
        any(~isfinite(shape(:)) | shape(:)<=0)
    error('psyrat:gamma17Margins','Expected positive finite shapes and one valid correlation per draw.');
end
% Expand the centered Gamma quantiles in orthonormal normal Hermite
% polynomials. With Gaussian pairing, degree j contributes rho^j times
% the product of the two coefficients. Raise the quadrature order for the
% draws whose value still changes by more than 1e-8 of its largest possible
% size. The difference of two orders is the error of the smaller one: with nu
% near 2 the value of order 24 is accurate, but only order 48 confirms it.
% Order 96 is the last. With nu below about .3 it can differ from order 48 by
% more than that. Its own error, compared with direct integration at correlations
% up to .95, is at most 6e-8 of the largest possible size for nu of .05 or more,
% 3e-4 for .0001 or more and 3.2e-3 for 1e-8 or more. With such low shapes two
% orders now and then agree by chance. The draw then stops early, with a larger
% error.
% Single draws reach such values at the corners of a surface over two moderators;
% there their G and D are near zero, and they must not stop the report. In draws
% chosen to be extreme, these errors changed G and D by less than 1e-5.
bound = 1./sqrt(shape(:,1).*shape(:,2));
[q,nshape] = standardizedCov(shape,rho,12);
retry = true(size(q));
for order=[24 48 96]
    low = q(retry);
    [q(retry),n] = standardizedCov(shape(retry,:),rho(retry),order);
    nshape = nshape+n;
    retry(retry) = ~isfinite(q(retry)) | abs(q(retry)-low)>1e-8.*bound(retry);
    if ~any(retry); break; end
end
end

function [cov,nshape] = standardizedCov(shape,rho,order)
% The coefficients of a margin depend on its shape alone, and smoothly. For
% many draws compute them on a grid of log shapes and interpolate with a cubic
% spline; the error is far below the 1e-8 that the caller compares with.
k = shape(:);
u = log(k);
step = .005;
nshape = ceil((max(u)-min(u))/step)+4;
if nshape < numel(k)/2
    grid = min(u)+step*(0:nshape-1);
    coeff = spline(grid,hermiteCoef(exp(grid'),order)',u')';
else
    nshape = numel(k);
    coeff = hermiteCoef(k,order);
end
nd = size(shape,1);
cov = sum(coeff(1:nd,:).*coeff(nd+1:end,:).*rho.^(1:order-1),2);
end

function coeff = hermiteCoef(k,order)
% Hermite coefficients 1 to order-1 of the centered unit-mean Gamma quantile,
% one row per shape.
[x,w] = psyrat_gauss_hermite(order);
H = ones(order,order);
H(:,2) = x;
for j=2:order-1
    H(:,j+1) = (x.*H(:,j)-sqrt(j-1)*H(:,j-1))/sqrt(j);
end
prob = repmat(0.5*erfc(abs(x')/sqrt(2)),numel(k),1);
shapes = repmat(k,1,order);
values = zeros(size(prob));
lo = x<=0;
values(:,lo) = gammaincinv(prob(:,lo),shapes(:,lo));
values(:,~lo) = gammaincinv(prob(:,~lo),shapes(:,~lo),'upper');
coeff = (values./k-1)*(w.*H(:,2:end));
end
