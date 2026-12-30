function versions = psyrat_checkversionsofdeps
%Check the versions of the dependents for PsyRAT
%
%

%This function just will examine whether the dependents are up to date.
%MatlabStan carries no version information in its own files; PsyRAT stamps its
%vendored bundle instead, and psyrat_matlabstan_bundleinfo reads that stamp.
%
%Input
% No inputs required in the command line
%
%Output
% versions - array with information regarding whether versions of the
% dependents are 0-old, 1-up to date, or 2-untested new versions.
% -1 means the version could not be determined; only matlabstan returns it,
% when no MatlabStan is on the path or its stamp cannot be parsed.
% 3 means the in-use copy is PsyRAT's own in-tree bundle with a would-be-old
% stamp (G56d); only matlabstan returns it, and it deliberately fails every
% "== 0" needs-update check because a dependents update cannot replace the
% bundle. See psyrat_matlabstan_bundleinfo for the full scale.
%   cmdstan - 1 for a ready pinned release, 0 if unavailable or incomplete
%   matlabstan - information for matlab stan
%   matlabprocessmanager - information for matlab process manager
%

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

versions = struct;
versions.cmdstan = [];
versions.matlabstan = [];
versions.matlabprocessmanager = [];

%pull the current versions of the dependents used by the toolbox
depvers = psyrat_dependentsversions;

% CmdStan versions are never inferred from manuals or missing probe output.
versions.cmdstan = double(~isempty(psyrat_locate_ready_cmdstan()));

%check the version of MatlabStan

%MatlabStan records no release version in any of its own files, so it cannot be
%checked the way CmdStan and MatlabProcessManager are. PsyRAT therefore stamps
%its vendored bundle with PSYRAT_PATCHLEVEL.txt, which carries both the upstream
%release and a PsyRAT patch level, and the stamp is read from whichever
%MatlabStan directory Matlab would actually load. This replaces the -1 "not
%useful" sentinel that used to be returned here.
%
%A directory with no stamp is reported as OLD rather than unknown: it predates
%stamping and therefore cannot contain PsyRAT's local patches to MatlabStan.
%-1 is still returned when no MatlabStan can be found at all, or when a stamp is
%present but unparseable.
msinfo = psyrat_matlabstan_bundleinfo;
versions.matlabstan = msinfo.status;


%check the version of MatlabProcessManager
%find the file that has the information about the version
mpm_filepath = which('processManager.m');

%load the file and pull the version information
mpm_file = fileread(mpm_filepath);
C = strsplit(mpm_file,'version = ');
str = C{2};
c_beg = strfind(str,'''');
mpm_ver = str(c_beg(1)+1:c_beg(2)-1);

%format version information for cmdstan that is used by the toolbox
mpm_used_parts = sscanf(depvers.matlabprocessmanager,'%d.%d.%d')';

%format version information for cmdstan that is found in the matlab path
mpm_found_parts = sscanf(mpm_ver,'%d.%d.%d')';

%compare cmdstan versions
for ii = 1:3
    if mpm_used_parts(ii) > mpm_found_parts(ii)
        versions.matlabprocessmanager = 0;
        break;
    elseif mpm_used_parts(ii) < mpm_found_parts(ii)
        versions.matlabprocessmanager = 2;
        break;
    elseif mpm_used_parts(ii) == mpm_found_parts(ii)
        versions.matlabprocessmanager = 1;
    end
end


end
