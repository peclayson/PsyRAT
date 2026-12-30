function out = psyrat_gamma_difftrt_contrast(alpha1,sd1,alpha2,sd2,rho,Q1,Q2,obs,nocc)
%PSYRAT_GAMMA_DIFFTRT_CONTRAST Stable Gamma 15/16 observed-score contrasts.
%   SD1, SD2, and RHO have one row per draw and six columns in the order
%   P,O,T,PO,PT,OT. ALPHA and Q are scalar or draw vectors. Q contains the
%   observation variance alone (population, typical-person, or own-person).
%   OBS is one count or [event1 event2]; NOCC is the shared occasion count.
%
%   MEAN and PROJECTED_MEAN are draw-by-seven arrays in P,O,T,PO,PT,OT,POT
%   order. RAW and PROJECTED add independent observation noise only to POT.
%   EVENT1 and EVENT2 contain the seven event mean-surface variances. This
%   function never combines an event's mean remainder with Q before taking
%   the contrast, and it never encodes a variance as a log standard deviation.
%
%   Each nonempty subset I of the six independent Gaussian factor blocks
%   contributes A=m1^2*prod(expm1(sd1.^2)), B analogously, and cross covariance
%   C=m1*m2*prod(expm1(rho.*sd1.*sd2)). Subsets are allocated by support union.
%   Schur products imply |C|<=sqrt(A*B). We compute their contrast as
%     (sqrt(A)-sqrt(B))^2 + 2*sqrt(A*B)*(1-sign(C)*exp(-H)),
%   where H=-log(abs(C)/sqrt(A*B)). Both summands are nonnegative. Stable
%   log ratios avoid subtracting nearly equal component variances or SDs.
%
%   The factor magnitude deficit uses h(a,b)=.5*log(expm1(a^2)*expm1(b^2))
%   -log(expm1(a*b)). For max(a,b)<=1, the Bernoulli expansion is factored as
%     h=(a-b)^2*[1/4 + sum B(2k)/(4k*(2k)!)*S(2k-1)^2],
%   S(j)=sum_{l=0}^j a^(j-l)*b^l, k=1:12. With M=max(a,b), r=M^4/(2*pi)^2,
%   its relative truncation error is at most
%     8*zeta(2)/M^2*r^13*(13-12*r)/(1-r)^2 <= 3.11e-19.
%   This follows from |B(2k)|/(2k)!=2*zeta(2k)/(2*pi)^(2k), the mean-value
%   bound on differences of powers, and h>=(a-b)^2/4. Floating-point roundoff
%   is separate from this analytic truncation bound.
%
%   Larger SDs use the exact positive-curvature integral, evaluated by
%   QUADGK with an explicitly checked relative error estimate. Its curvature
%   has a bounded Bernoulli expansion for v<=1 (relative truncation <1e-17).
%   A failure of that numerical error check raises an error; no negative
%   contrast is clipped. QUADGK's estimate is an integration diagnostic,
%   not a formal interval-arithmetic enclosure.
%
%   With nested shared ordinal trial levels, n1<=n2, the projected contrast
%   is D/n2 + V1*(n2-n1)/(n1*n2). This nonnegative form exactly equals the
%   covariance-of-averages formula for integer balanced counts. Fractional
%   counts retain the toolbox's effective-count projection convention.
%   Ordinary binary64 range limits still apply: extreme exponential moments
%   or tiny intermediate deficits can overflow/underflow. Finite inputs alone
%   do not imply representable outputs or unrestricted relative accuracy.

[alpha1,sd1,alpha2,sd2,rho,Q1,Q2] = local_inputs( ...
    alpha1,sd1,alpha2,sd2,rho,Q1,Q2);
if ~isnumeric(obs) || ~isreal(obs) || ~ismember(numel(obs),[1 2]) || ...
        any(~isfinite(obs(:))) || any(obs(:)<=0) || ...
        ~isnumeric(nocc) || ~isreal(nocc) || ~isscalar(nocc) || ...
        ~isfinite(nocc) || nocc<=0
    error('psyrat:gammaContrastCounts','Counts must be finite and positive; nocc must be shared.');
end
obs=obs(:).'; if isscalar(obs); obs=[obs obs]; end
ndraw=size(sd1,1);
v1=sd1.^2; v2=sd2.^2;
if any(~isfinite(v1(:))) || any(~isfinite(v2(:)))
    error('psyrat:gammaContrastRange','Squared log-scale SDs must be finite.');
end
logq1=local_logq(sd1,v1); logq2=local_logq(sd2,v2);
delta_v=(sd1-sd2).*(sd1+sd2);
delta_logq=zeros(ndraw,6);
H=zeros(ndraw,6);
for j=1:6
    both=sd1(:,j)>0 & sd2(:,j)>0;
    delta_logq(both,j)=local_logq_difference(sd1(both,j),sd2(both,j));
    active=both & rho(:,j)~=0;
    if any(active)
        a=sd1(active,j); b=sd2(active,j); r=abs(rho(active,j));
        g=a.*b;
        hj=local_h(a,b)+local_rho_deficit(g,r);
        neg=rho(active,j)<0;
        % |expm1(-r*g)|=expm1(r*g)*exp(-r*g).
        hj(neg)=hj(neg)+r(neg).*g(neg);
        H(active,j)=hj;
    end
    H(~active,j)=Inf;
end
logm1=alpha1+.5*sum(v1,2); logm2=alpha2+.5*sum(v2,2);
delta_logm=(alpha1-alpha2)+.5*sum(delta_v,2);
supports=[1 2 4 3 5 6];
support_columns=[1 2 4 3 5 6 7]; % indexed by the support bit mask
event1=zeros(ndraw,7); event2=event1; contrast=event1;
for mask=1:63
    included=logical(bitget(mask,1:6));
    support=0;
    for j=find(included); support=bitor(support,supports(j)); end
    col=support_columns(support);
    la=2*logm1+sum(logq1(:,included),2);
    lb=2*logm2+sum(logq2(:,included),2);
    A=exp(la); B=exp(lb);
    event1(:,col)=event1(:,col)+A;
    event2(:,col)=event2(:,col)+B;
    has_a=all(sd1(:,included)>0,2);
    has_b=all(sd2(:,included)>0,2);
    d=A+B; % Includes exactly-zero SD and exactly-zero covariance limits.
    shared=has_a & has_b & all(rho(:,included)~=0,2);
    if any(shared)
        lr=delta_logm(shared)+.5*sum(delta_logq(shared,included),2);
        lmax=la(shared); other=lr<0; bb=lb(shared); lmax(other)=bb(other);
        diff2=exp(lmax+2*log(-expm1(-abs(lr))));
        hs=sum(H(shared,included),2);
        sg=prod(sign(rho(shared,included)),2);
        ld=log(-expm1(-hs));
        negative=sg<0;
        ld(negative)=log1p(exp(-hs(negative)));
        cross=exp(log(2)+.5*(la(shared)+lb(shared))+ld);
        d(shared)=diff2+cross;
    end
    contrast(:,col)=contrast(:,col)+d;
end
projected=contrast;
trialcols=[3 5 6 7]; occasioncols=[2 4 6 7];
[small,which]=min(obs); large=max(obs);
if which==1; smaller_event=event1; else; smaller_event=event2; end
extra=((large-small)/large)/small;
projected(:,trialcols)=contrast(:,trialcols)./large;
if extra>0
    projected(:,trialcols)=projected(:,trialcols)+smaller_event(:,trialcols).*extra;
end
projected(:,occasioncols)=projected(:,occasioncols)./nocc;
out=struct('mean',contrast,'projected_mean',projected, ...
    'event1',event1,'event2',event2,'observation',[Q1 Q2]);
out.raw=contrast;
out.raw(:,7)=out.raw(:,7)+Q1+Q2;
out.projected=projected;
out.projected(:,7)=out.projected(:,7)+(Q1./obs(1)+Q2./obs(2))./nocc;
end

function logq=local_logq(s,v)
logq=-Inf(size(s));
positive=s>0;
small=positive & v<=1e-8;
x=v(small);
% log(expm1(v)/v)=v/2+v^2/24-v^4/2880+..., with tiny remainder here.
logq(small)=2*log(s(small))+.5*x+x.^2/24;
other=positive & ~small;
x=v(other);
logq(other)=x+log(-expm1(-x));
end

function d=local_logq_difference(a,b)
d=zeros(size(a));
different=a~=b;
if ~any(different); return; end
aa=max(a(different),b(different)); bb=min(a(different),b(different));
dv=(aa-bb).*(aa+bb); x=aa.^2; y=bb.^2;
z=zeros(size(aa));
tiny=x<=1e-8;
z(tiny)=2*local_log_sd_ratio(aa(tiny),bb(tiny)) + ...
    .5*dv(tiny)+dv(tiny).*(x(tiny)+y(tiny))/24;
other=~tiny;
z(other)=local_log1p_expm1_ratio(dv(other),y(other), ...
    2*(log(aa(other))-log(bb(other))));
sg=sign(a(different)-b(different));
d(different)=sg.*z;
end

function d=local_log_sd_ratio(a,b)
% Inputs obey a>=b>0. Use log1p near equality without overflowing a/b.
d=zeros(size(a)); near=(a-b)<=b;
d(near)=log1p((a(near)-b(near))./b(near));
d(~near)=log(a(~near))-log(b(~near));
end

function d=local_rho_deficit(g,r)
d=zeros(size(g));
different=r~=1;
if ~any(different); return; end
x=g(different); rr=r(different);
z=zeros(size(x)); tiny=x<=1e-8;
% This form retains -log(r) even when (1-r)*g underflows. The omitted
% exprel-series term is O((1-r)*g^4), below double precision in this regime.
z(tiny)=-log(rr(tiny)) + .5*(1-rr(tiny)).*x(tiny) + ...
    (1-rr(tiny)).*(1+rr(tiny)).*x(tiny).^2/24;
other=~tiny;
dx=(1-rr(other)).*x(other); y=rr(other).*x(other);
z(other)=local_log1p_expm1_ratio(dx,y,-log(rr(other)));
d(different)=z;
end

function out=local_log1p_expm1_ratio(dx,y,small_limit)
% log1p(expm1(dx)/(1-exp(-y))). The supplied limit handles a product that
% underflows to zero; its omitted exprel correction is below realmin.
out=zeros(size(dx));
zero=y==0;
if any(zero)
    out(zero)=small_limit(zero)+local_log_exprel(dx(zero));
end
nonzero=~zero;
if any(nonzero)
    x=dx(nonzero); yy=y(nonzero);
    lognum=x+log(-expm1(-x));
    t=lognum-log(-expm1(-yy));
    z=zeros(size(t)); positive=t>0;
    z(positive)=t(positive)+log1p(exp(-t(positive)));
    z(~positive)=log1p(exp(t(~positive)));
    out(nonzero)=z;
end
end

function y=local_log_exprel(x)
y=zeros(size(x));
tiny=x<=1e-8;
y(tiny)=.5*x(tiny)+x(tiny).^2/24;
y(~tiny)=x(~tiny)+log(-expm1(-x(~tiny)))-log(x(~tiny));
end

function h=local_h(a,b)
h=zeros(size(a));
different=a~=b;
small=different & max(a,b)<=1;
if any(small)
    aa=a(small); bb=b(small);
    coefficients=[1/48 -1/5760 1/362880 -1/19353600 1/958003200 ...
        -691/31384184832000 1/2092278988800 ...
        -3617/341459930972160000 43867/183927391818153984000 ...
        -174611/32114306507931648000000 77683/620448401733239439360000 ...
        -236364091/81303558563123696133734400000];
    bracket=.25*ones(size(aa));
    powers=ones(size(aa)); sum_powers=ones(size(aa));
    for j=1:23
        powers=powers.*aa;
        sum_powers=powers+bb.*sum_powers;
        if mod(j,2)==1
            k=(j+1)/2;
            bracket=bracket+coefficients(k).*sum_powers.^2;
        end
    end
    h(small)=(aa-bb).^2.*bracket;
end
large=find(different & ~small);
for k=large(:).'
    aa=max(a(k),b(k)); bb=min(a(k),b(k));
    % log1p is essential when SDs differ by only a few ulps.
    delta=local_log_sd_ratio(aa,bb);
    logg=log(aa)+log(bb);
    fun=@(u)(1-u).*(local_curvature(exp(logg+delta*u)) + ...
        local_curvature(exp(logg-delta*u)));
    tolerance=5e-13;
    [val,err]=quadgk(fun,0,1,'AbsTol',0,'RelTol',tolerance, ...
        'MaxIntervalCount',1000);
    if ~isfinite(val) || val<=0 || ~isfinite(err) || err>tolerance*val
        error('psyrat:gammaContrastIntegral', ...
            'The positive lognormal-correlation integral did not meet its relative error criterion.');
    end
    h(k)=.5*delta^2*val;
end
end

function y=local_curvature(v)
% F''(log(v)) for F(x)=log(expm1(exp(x))), evaluated without tiny-v
% cancellation. For v<=1 the 12-term Bernoulli curvature series has a
% uniform relative remainder below 1e-17 (absolute-series tail bound).
y=zeros(size(v));
small=v<=1;
x=v(small); xx=x.^2;
% Derive these coefficients from h's Bernoulli coefficients to avoid a
% separate normalization convention: curvature coefficient is 8*k^2*c_k.
hcoeff=[1/48 -1/5760 1/362880 -1/19353600 1/958003200 ...
    -691/31384184832000 1/2092278988800 ...
    -3617/341459930972160000 43867/183927391818153984000 ...
    -174611/32114306507931648000000 77683/620448401733239439360000 ...
    -236364091/81303558563123696133734400000];
coeff=8*(1:12).^2.*hcoeff;
poly=coeff(end)*ones(size(x));
for k=11:-1:1; poly=coeff(k)+xx.*poly; end
y(small)=.5*x+xx.*poly;
x=v(~small);
y(~small)=x.*(-expm1(log1p(x)-x))./(-expm1(-x)).^2;
end

function [a,s,b,t,r,q,w]=local_inputs(a,s,b,t,r,q,w)
if ~isnumeric(s) || ~isreal(s) || size(s,2)~=6 || ndims(s)>2 || ...
        ~isnumeric(t) || ~isreal(t) || size(t,2)~=6 || ndims(t)>2 || ...
        ~isnumeric(r) || ~isreal(r) || size(r,2)~=6 || ndims(r)>2
    error('psyrat:gammaContrastShape','SD and correlation arrays must have six columns.');
end
args={a,b,q,w};
for k=1:numel(args)
    x=args{k};
    if ~isnumeric(x) || ~isreal(x) || isempty(x) || ~isvector(x)
        error('psyrat:gammaContrastShape','Alpha and observation variance inputs must be vectors.');
    end
end
a=a(:); b=b(:); q=q(:); w=w(:);
n=max([numel(a),numel(b),numel(q),numel(w),size(s,1),size(t,1),size(r,1)]);
args={a,s,b,t,r,q,w};
for k=1:numel(args)
    x=args{k};
    if size(x,1)==1; args{k}=repmat(x,n,1);
    elseif size(x,1)~=n
        error('psyrat:gammaContrastShape','All inputs must have one row or the same draw count.');
    end
end
[a,s,b,t,r,q,w]=args{:};
if any(~isfinite(a)) || any(~isfinite(b)) || any(~isfinite(s(:))) || ...
        any(~isfinite(t(:))) || any(~isfinite(r(:))) || ...
        any(~isfinite(q)) || any(~isfinite(w)) || any(s(:)<0) || ...
        any(t(:)<0) || any(abs(r(:))>1) || any(q<0) || any(w<0)
    error('psyrat:gammaContrastDomain','Inputs must be finite, with nonnegative SDs/Q and valid correlations.');
end
end
