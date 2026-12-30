function out = psyrat_rel_diffdynrel_trt_shared_gamma(p,z1,z2,obs,nocc,reltype,ci)
% Population surfaces and observed component matrices for shared-shape Gamma 18.
ndim = 1+~isempty(z2);
n1 = numel(z1); n2=max(1,numel(z2));
edge=(1-ci)/2;
ops=psyrat_dynrel_grid;
names={'G','D','ICCg','ICCd','residual_covariance'};
for j=1:numel(names); out.(names{j})=ops.empty(n1,n2); end
out.sige_pt=nan(n1,n2);
rows=cell(n1,n2);
components=["Person";"Trial";"Visit";"Person x trial";"Person x visit";"Trial x visit";"Three-way + observation"];
for i=1:n1
    for k=1:n2
        z=z1(i);
        if ndim==2; z=[z z2(k)]; end
        draws=psyrat_gamma18_draws(p,z,obs,nocc,reltype);
        draws.residual_covariance=draws.cov_AB(:,7);
        for j=1:numel(names)
            name=names{j}; v=draws.(name);
            interval=quantile(v,[edge 1-edge]);
            out.(name).pt(i,k)=mean(v);
            out.(name).ll(i,k)=interval(1); out.(name).ul(i,k)=interval(2);
        end
        out.sige_pt(i,k)=mean(sqrt(draws.var_difference(:,7)));
        T=table(repmat(z(1),7,1),components,'VariableNames',{'z1','Component'});
        if ndim==2; T=addvars(T,repmat(z(2),7,1),'After','z1','NewVariableNames','z2'); end
        for key=["var_A","var_B","cov_AB","var_difference"]
            x=draws.(key); q=quantile(x,[edge 1-edge],1);
            T.(key)=mean(x,1)'; T.(key+"_low")=q(1,:)'; T.(key+"_high")=q(2,:)';
        end
        rows{i,k}=T;
    end
end
out.components=vertcat(rows{:});
for j=1:numel(names); out.(names{j})=ops.squeeze(out.(names{j}),ndim); end
out.sige_pt=ops.squeeze1d(out.sige_pt,ndim);
out.z1=z1; out.z2=z2;
end
