function [home,version,ranok,detail,selector,state,migrationSource] = psyrat_locate_ready_cmdstan()
% Check readiness without launching programs from an unrecorded installation.
[home,version,ranok,detail,selector,state] = psyrat_locate_cmdstan('passive');
migrationSource = '';
if isempty(home)
    return;
end
[ok,detail] = psyrat_cmdstan_install_ready(home);
if ok
    % The managed readiness check verifies actual compiler and summary startup.
    ranok = true;
    return;
end
if nargout >= 7 && ~strcmp(selector,'PSYRAT_TEST_CMDSTAN_PATH')
    [~,~,migrationSource] = psyrat_cmdstan_external_build(home);
end
detail = sprintf('CmdStan at %s is incomplete. %s',home,detail);
if ~isempty(selector)
    detail = sprintf('%s=%s. %s',selector,getenv(selector),detail);
end
home = '';
version = '';
state = 'incomplete';
end
