function [intervals, meanSquares] = psyrat_case24_sem_limits(y)
% Approximate 95% generalized pivotal absolute SEM intervals for a complete observed
% panel. Rows index participants, columns occasions and pages ordinal splits.
% Call only for a previously issued native observed-score fit. CE and CS
% form the two rows. The 1st and 96th percentiles retain 95% pivot probability.
validateattributes(y,{'double'},{'real','finite','nonempty'});
dims=size(y);
assert(numel(dims)==3 && all(dims>=2),'case24:rectangle','Expected at least two levels on each of three facets.');
P=dims(1);O=dims(2);S=dims(3);
meanSquares=zeros(2,2);
intervals=zeros(2,2);
for j=1:2
    if j==1
        marginal=reshape(mean(y,2),P,S);
        levels=S; repeat=O;
    else
        marginal=mean(y,3);
        levels=O; repeat=S;
    end
    facet=mean(marginal,1)-mean(marginal,'all');
    interaction=marginal-mean(marginal,2)-facet;
    df=[levels-1,(P-1)*(levels-1)];
    ms=[repeat*P*sum(facet.^2),repeat*sum(interaction.^2,'all')]./df;
    meanSquares(j,:)=ms;
    coeff=ms.*df.*[1 P-1]/(P*O*S);
    scale=max(coeff);
    if scale==0; continue; end
    coeff=coeff/scale;
    prob=[.01,.96];
    if nnz(coeff)==1
        active=coeff>0;
        intervals(j,:)=sqrt(scale)*sqrt(coeff(active)./chi2inv(1-prob,df(active)));
        continue
    end
    for k=1:2
        % Chi-square sum independent of the Beta fraction. Integrating over
        % a uniform variate also avoids an underflowing Beta density at large df.
        cdf=@(z) integral(@(u) conditional_cdf(u,z,coeff,df),0,1,...
            'RelTol',2e-9,'AbsTol',1e-11);
        hi=sum(coeff./chi2inv((1-prob(k))/2,df));
        intervals(j,k)=sqrt(scale)*sqrt(fzero(@(z)cdf(z)-prob(k),[0 hi]));
    end
end
end

function value=conditional_cdf(u,z,coeff,df)
if z==0
    value=zeros(size(u));return
end
r=betainv(u,df(1)/2,df(2)/2);
q=zeros(size(r));
if coeff(1)>0; q=q+coeff(1)./r; end
if coeff(2)>0; q=q+coeff(2)./(1-r); end
value=gammainc(q/(2*z),sum(df)/2,'upper');
end
