function psyrat_project_save(varargin)
%Save PsyRAT ERP import/scoring project to .psyratproj file.
%
% psyrat_project_save('project',project,'file','/tmp/my.psyratproj')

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

if mod(length(varargin),2)
    error('varargin:incomplete','Inputs are incomplete. Provide name/value pairs.');
end

project = [];
outfile = '';

for i = 1:2:length(varargin)
    key = lower(char(string(varargin{i})));
    val = varargin{i+1};
    switch key
        case 'project'
            project = val;
        case 'file'
            outfile = char(string(val));
        otherwise
            error('varargin:unknown','Unknown option ''%s''.',key);
    end
end

if isempty(project)
    error('psyrat_project:missingProject', ...
        'Input ''project'' is required.');
end

if isempty(outfile)
    error('psyrat_project:missingFile', ...
        'Output ''file'' is required.');
end

[folder,~,ext] = fileparts(outfile);
if isempty(ext)
    outfile = [outfile '.psyratproj'];
    [folder,~,~] = fileparts(outfile);
end

if isempty(folder)
    folder = pwd;
    outfile = fullfile(folder,outfile);
end

if exist(folder,'dir') ~= 7
    error('psyrat_project:savePathMissing', ...
        'Output folder does not exist: %s',folder);
end

project.updated_utc = psyrat_iso8601_utc;
report = psyrat_project_validate(project);
if ~report.ok
    error(report.errors(1).id,'%s',report.errors(1).message);
end

%Write a new file beside the old one and rename it, so that an interrupted save
%leaves the earlier project as it was (G231).
[ok,info] = fileattrib(folder);   %full path, for Java
if ~ok
    error('psyrat_project:savePathMissing','Cannot read the save folder %s: %s',folder,info);
end
[~,name,ext] = fileparts(outfile);
outfile = fullfile(info.Name,[name ext]);
staged = java.io.File([tempname(info.Name) '.mat']);
remove_stage = onCleanup(@() staged.delete()); %#ok<NASGU>
save(char(staged.getPath()),'project','-v7.3');
options = javaArray('java.nio.file.CopyOption',2);
options(1) = java.nio.file.StandardCopyOption.ATOMIC_MOVE;
options(2) = java.nio.file.StandardCopyOption.REPLACE_EXISTING;
target = java.io.File(outfile).toPath();
try
    java.nio.file.Files.move(staged.toPath(),target,options);
catch
    %some shared folders cannot replace a file in one step
    options = javaArray('java.nio.file.CopyOption',1);
    options(1) = java.nio.file.StandardCopyOption.REPLACE_EXISTING;
    java.nio.file.Files.move(staged.toPath(),target,options);
end

end
