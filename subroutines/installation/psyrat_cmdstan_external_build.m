function [eligible,detail,source] = psyrat_cmdstan_external_build(candidate)
%PSYRAT_CMDSTAN_EXTERNAL_BUILD Passively identify a migration candidate.
% The result only qualifies a side-by-side build from the official archive.
% It does not certify or execute any program from the existing folder.
source = '';
[active,detail] = psyrat_cmdstan_bundle_active();
eligible = false;
if ~active
    return;
end
[eligible,detail,~,root] = psyrat_cmdstan_install_check(candidate,'migration-source');
if eligible
    source = root;
end
end
