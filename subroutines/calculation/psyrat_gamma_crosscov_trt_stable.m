function cov = psyrat_gamma_crosscov_trt_stable(varargin)
%Stable full shared-factor cross-event covariance for new gamma15/16.
%Arguments1:20 match psyrat_gamma_crosscov_trt; optional argument21 is
%observation covariance (zero for new independent-observation designs).
%Products of expm1(log covariance) are assigned to their support union.
%Unlike variances these terms may be signed; none is clipped.
if ~any(nargin == [20 21])
    error('varargin:incomplete','Expected20 mean-component arguments and optional observation covariance.');
end
cov = psyrat_gamma_crosscov_trt(varargin{1:20});
grow = ones(size(cov.cov_p));
x = cell(1,20);
for k=1:20; x{k}=varargin{k}(:).*grow; end
V1=x{2}.^2+x{3}.^2+x{4}.^2+x{5}.^2+x{6}.^2+x{7}.^2;
V2=x{9}.^2+x{10}.^2+x{11}.^2+x{12}.^2+x{13}.^2+x{14}.^2;
B=exp(x{1}+.5*V1).*exp(x{8}+.5*V2);
a=[x{15}.*x{2}.*x{9},x{16}.*x{3}.*x{10},x{17}.*x{4}.*x{11},...
    x{18}.*x{5}.*x{12},x{19}.*x{6}.*x{13},x{20}.*x{7}.*x{14}];
q=expm1(a);
cov.cov_p=B.*q(:,1); cov.cov_o=B.*q(:,2); cov.cov_t=B.*q(:,3);
cov.cov_po=B.*(q(:,1).*q(:,2)+exp(a(:,1)+a(:,2)).*q(:,4));
cov.cov_pt=B.*(q(:,1).*q(:,3)+exp(a(:,1)+a(:,3)).*q(:,5));
cov.cov_ot=B.*(q(:,2).*q(:,3)+exp(a(:,2)+a(:,3)).*q(:,6));
%P=1,O=2,T=4; each factor's support is a bit mask.
support=[1 2 4 3 5 6]; remainder=zeros(size(B));
for mask=1:63
    members=find(bitand(mask,2.^(0:5))>0); union=0;
    for j=members; union=bitor(union,support(j)); end
    if union==7; remainder=remainder+prod(q(:,members),2); end
end
cov.cov_res=B.*remainder;
cov.cov_mu_total=B.*expm1(sum(a,2));
if nargin==21; obs=varargin{21}(:).*grow; else; obs=zeros(size(B)); end
cov.cov_e_obs=obs; cov.cov_res_e_obs=cov.cov_res+obs;
end
