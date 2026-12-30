function [G,D] = gamma29Reference(alpha,logSigma,covariances,nt,no)
% Independent reference. Rows of the result correspond to CE, CS, CES.
% Product expansion of six multiplicative factors indexed by P=1,T=2,O=4
% and their pairs. The union of the index sets determines the component
% of each of the 63 nonempty products. No PsyRAT calculation is used.
% The events are not measured together, so the error (component 7) has
% variances and no covariances (owner ruling, 2026-11-09). The lognormal
% means imply small ones, which the coefficient leaves out by definition
% (in the held test they would move G by less than .0001).
facets = [1 2 4 3 5 6];
mu = exp(alpha + .5*diag(sum(covariances,3))');
v = expm1(covariances);
parts = zeros(4,4,7);
for subset = 1:63
    term = mu'*mu;
    mask = 0;
    for j = 1:6
        if bitget(subset,j)
            mask = bitor(mask,facets(j));
            term = term .* v(:,:,j);
        end
    end
    parts(:,:,mask) = parts(:,:,mask) + term;
end
parts(:,:,7) = diag(diag(parts(:,:,7))' + exp(2*logSigma));
c = [1 -1 -1 1];
signal = zeros(3,1); relative = signal; absolute = signal;
for mask = 1:7
    count = ones(1,4);
    if bitand(mask,2), count = count.*nt; end
    if bitand(mask,4), count = count.*no; end
    value = (c./count)*parts(:,:,mask)*c';
    random = bitand(mask,[2;4;6])~=0;
    if bitand(mask,1)
        signal(~random) = signal(~random) + value;
        relative(random) = relative(random) + value;
    end
    absolute(random) = absolute(random) + value;
end
G = signal./(signal+relative);
D = signal./(signal+absolute);
end
