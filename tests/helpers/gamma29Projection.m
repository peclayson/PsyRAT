function [surface,st] = gamma29Projection(rel,nt,no)
% Keep the original summary grid and the actual participant table intact.
% Request a separate typical-person CES surface at z=0, on the same draws.
s = psyrat_dynrel_summary(rel,'ngrid',3,'obs',nt,'nocc',no,'reltype',3,'CI',.95);
st = s.strata;
args = {'ndim',1,'CI',.95,'reltype',3,'obs',nt,'nocc',no,'z1',0};
for f = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id','sd_trl','cor_trl', ...
         'sd_occ','cor_occ','sd_tid','cor_tid','sd_oid','cor_oid','sd_to','cor_to'}
    args = [args {f{1},cell2mat(rel.out.(f{1}){1})}]; %#ok<AGROW>
end
surface = psyrat_rel_dodiffdynrel_trt_gamma_ls(args{:});
assert(isscalar(st) && isequal(st.obs_ev,nt) && isequal(st.nocc_ev,no) && ...
    isequal(surface.obs,nt) && isequal(surface.nocc,no) && ...
    isequal(surface.z1,0) && isequal(surface.reltype,3) && ...
    isequal(surface.n_draws,st.n_draws) && isequal(size(st.z1),[1 3]) && ...
    all(isfinite(st.z1)), 'criteria:gamma29','Inconsistent projection.');
end
