function [home,version,ranok,detail,selector,state] = psyrat_locate_cmdstan(varargin)
% Resolve the exact CmdStan installation used by bundled MatlabStan.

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

home = '';
version = '';
ranok = false;
selector = '';
state = 'unavailable';
[active,detail] = psyrat_cmdstan_bundle_active();
if ~active
    return;
end
try
    [home,version,ranok,detail,selector,state] = mstan.stan_home(varargin{:});
catch err
    detail = sprintf('The bundled CmdStan resolver failed: %s',err.message);
end
end
