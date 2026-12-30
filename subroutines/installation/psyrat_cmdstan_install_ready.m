function [ok,detail] = psyrat_cmdstan_install_ready(home)
% Check installation readiness at an absolute CmdStan root without fitting.
[ok,detail] = psyrat_cmdstan_install_check(home,'ready');
end
