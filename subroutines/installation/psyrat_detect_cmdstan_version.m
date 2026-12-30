function [verstr,home,ranok,detail,selector,state] = psyrat_detect_cmdstan_version()
% Return the version only when the selected root and compiler pass the pin.
% ranok is true when the selected compiler exited successfully. A malformed
% banner can leave both verstr and home empty even when ranok is true.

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

[home,verstr,ranok,detail,selector,state] = psyrat_locate_cmdstan();
end
