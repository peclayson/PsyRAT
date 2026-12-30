function filename = psyrat_gamma_shared_init(data, priors, filename)
% Start the margins on the observed event scales. CmdStan independently
% initializes the correlation factors in each chain. JSON preserves
% matrix dimensions even with only one moderator term.
init.b = log([median(data.meas1),median(data.meas2)]);
init.b_nu = repmat(priors.gamma.nu_center,1,2);
init.sd_id = repmat(priors.gamma.sig_u,1,2);
init.sd_trl = repmat(priors.gamma.sig_trl,1,2);
init.rho_e = 0;
init.b_dim = num2cell(zeros(data.KDIM,2),2);
init.b_nu_dim = init.b_dim;
init.z_id = repmat({num2cell(zeros(1,data.NSUB))},2,1);
init.z_trl = repmat({num2cell(zeros(1,data.NTRL))},2,1);
%Resolve a relative path against MATLAB's current folder before the
%Stan wrapper switches its working directory. Leave absolute paths alone.
[parent,name,ext]=fileparts(filename);
if isempty(parent); parent=pwd; end
if ~isfolder(parent)
    error('varargin:cmdstanoutdir','The model output directory does not exist.');
end
folder=java.io.File(parent);
if ~folder.isAbsolute()
    parent=fullfile(pwd,parent);
end
filename=fullfile(parent,[name ext]);
fid = fopen(filename,'w');
if fid<0; error('psyrat:gamma17Init','Cannot write initial values to %s.',filename); end
closeFile = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(init));
end
