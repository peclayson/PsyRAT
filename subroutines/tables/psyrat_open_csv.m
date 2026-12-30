function fid = psyrat_open_csv(file)
%PSYRAT_OPEN_CSV Open a CSV file for an export, or say why it cannot be saved.
%
% fid = psyrat_open_csv(file)
%
%A file that is open in another program or a folder without write permission
%made the save stop with a MATLAB message about an invalid file identifier (G231).
%Shows the dialog of psyrat_replace_workbook and raises an error, so the caller
%reports no success. A file that exists is unchanged in that case.
%
%Input
% file - full path of the CSV file
%
%Output
% fid - file identifier, open for writing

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

[fid,why] = fopen(file,'w');
if fid ~= -1; return; end
[~,name,ext] = fileparts(file);
lines = {[name ext ' was not saved.'];
    sprintf('The file could not be opened for writing (%s).',why);
    ['Close it if it is open in another program, or choose another name ' ...
    'or folder, and save again.']};
errordlg(lines,'File Not Saved','modal');
error('psyrat:openCsv','%s',strjoin(lines',' '));

end
