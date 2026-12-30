function [ok,home] = psyrat_require_min_cmdstan(minver,mode)
% Require a complete pinned CmdStan installation and any caller minimum.
% A successful return binds the caller to the canonical resolved directory.

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.
%

if nargin < 1 || isempty(minver)
    minver = '2.40.0';
end
if nargin < 2 || isempty(mode)
    mode = 'error';
end
depvers = psyrat_dependentsversions();
[home,verstr,ranok,detail] = psyrat_locate_ready_cmdstan();
ok = ranok && ~isempty(home) && strcmp(verstr,depvers.cmdstan) && ...
    ~isempty(regexp(char(minver),'^[0-9]+\.[0-9]+\.[0-9]+$','once')) && ...
    psyrat_version_ge(verstr,minver);
if ok
    return;
end
home = '';
msg = sprintf(['PsyRAT requires the pinned CmdStan %s release. %s\n' ...
    'Use psyrat_installdependents or set the active selector to a complete installation.'], ...
    depvers.cmdstan,detail);
if strcmpi(mode,'warn')
    warning('PsyRAT:cmdstanVersion','%s',msg);
else
    error('PsyRAT:cmdstanVersion','%s',msg);
end
end
