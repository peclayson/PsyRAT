function txt = psyrat_cutoff_text(cutoff)
%PSYRAT_CUTOFF_TEXT A coefficient cutoff for a window title.
%
% txt = psyrat_cutoff_text(cutoff)
%
%Two decimals when they are exact ('0.70'), otherwise as many as the value needs
%('0.705', which two decimals would print as 0.70 or 0.71) (G229).
%
%Input
% cutoff - the cutoff, a number from 0 to 1
%
%Output
% txt - char row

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

txt = sprintf('%0.2f',cutoff);
if abs(str2double(txt) - cutoff) > 1e-10
    txt = sprintf('%g',cutoff);
end
end
