function psyrat_installdependents(varargin)
% Guided installation of the pinned CmdStan release alongside PsyRAT's bundle.
% Accepts the legacy 'depvercheck' option used by the startup update dialog.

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

if ~isempty(varargin) && (numel(varargin) ~= 2 || ~strcmp(varargin{1},'depvercheck'))
    error('varargin:incomplete','Expected the optional ''depvercheck'' name-value pair.');
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
[restart,retainedPath,installed,locationCancelled] = local_install(root);
if ~isempty(retainedPath)
    path(retainedPath);
end
if ~isempty(installed)
    psyrat_savepath_safe;
    fprintf('Installed and selected pinned CmdStan at %s.\n',installed);
end
if restart
    psyrat_start;
end
if locationCancelled
    errordlg('Location not selected','File Error','modal');
end
end

function [restart,retainedPath,installed,locationCancelled] = local_install(root)
restart = false;
retainedPath = '';
installed = '';
locationCancelled = false;
originalPath = path;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
if ~psyrat_cmdstan_bundle_active()
    addpath(genpath(fullfile(root,'bundled_dependents')),'-begin');
end
[active,detail] = psyrat_cmdstan_bundle_active();
if ~active
    error('CmdStan:bundleUnavailable','%s',detail);
end
[home,~,~,detail,selector,state,migrationSource] = psyrat_locate_ready_cmdstan();
if ~isempty(home)
    fprintf('The pinned CmdStan installation is already selected at %s.\n',home);
    retainedPath = path;
    restart = true;
    return;
end

migrating = ~isempty(migrationSource);
if migrating
    answer = questdlg({sprintf('Existing CmdStan folder: %s',migrationSource); ...
        'PsyRAT can build a verified copy from the official release in a separate folder.'; ...
        'PsyRAT will select the new copy for this MATLAB session after verification.'}, ...
        'Existing CmdStan Installation','Build Verified Copy','Cancel','Cancel');
    if ~strcmp(answer,'Build Verified Copy')
        return;
    end
    parent = uigetdir(fileparts(migrationSource), ...
        'Choose an existing parent folder for the verified CmdStan copy');
    if isequal(parent,0)
        return;
    end
elseif ~isempty(selector)
    errordlg({detail; sprintf(['Point %s to a complete CmdStan installation ' ...
        'or clear it and rerun psyrat_installdependents to install in a new folder.'],selector)}, ...
        'CmdStan selection','modal');
    return;
elseif any(strcmp(state,{'ambiguous','incomplete'}))
    errordlg(detail,'CmdStan selection','modal');
    return;
else
    [~,savepath] = uiputfile('PsyRATDependents', ...
        'Where would you like to save the directory for the dependents?');
    if isequal(savepath,0)
        retainedPath = path;
        restart = true;
        locationCancelled = true;
        return;
    end
    parent = fullfile(savepath,'PsyRATDependents');
    if ~isfolder(parent)
        [ok,msg] = mkdir(parent);
        if ~ok
            error('CmdStan:installDirectory','Could not create %s. %s',parent,msg);
        end
    end
end
parent = char(java.io.File(parent).getCanonicalPath());
if ~migrating
    local_require_toolchain();
end

depcheck = struct('CLT',1,'cmdstan',0,'cmdbuild',0,'mstan',1,'mpm',1);
psyrat_guistatus(depcheck);
installerGui = findobj('Type','figure','Tag','psyrat_instgui');
closeGui = onCleanup(@() close(installerGui(isgraphics(installerGui)))); %#ok<NASGU>
if migrating
    migrated = psyrat_migrate_cmdstan240(migrationSource,parent);
    selected = psyrat_select_migrated_cmdstan240(migrated,migrationSource,selector);
    fprintf('Built and selected pinned CmdStan at %s for this MATLAB session.\n',selected);
else
    installed = psyrat_install_cmdstan240(parent);
    addpath(installed,'-begin');
    [home,~,~,detail] = psyrat_locate_ready_cmdstan();
    if ~strcmp(home,installed)
        error('CmdStan:installedSelection', ...
            'The installation in %s could not be selected. %s Set STAN_HOME to this root.', ...
            installed,detail);
    end
    retainedPath = path;
end
clear closeGui
restart = true;
end

function local_require_toolchain()
[makeStatus,~] = system(mstan.cmdstan_child_command('make --version'));
if ismac
    [compilerStatus,~] = system('xcode-select -p');
    if compilerStatus ~= 0
        error('CLT:notinstalled', ...
            'Install Xcode Command Line Tools using xcode-select --install and retry.');
    end
else
    [compilerStatus,~] = system(mstan.cmdstan_child_command('g++ --version'));
end
if makeStatus ~= 0 || compilerStatus ~= 0
    error('CmdStan:toolchainUnavailable', ...
        'CmdStan needs Make and a C++ toolchain on the system path. On Windows, use Rtools.');
end
end

function psyrat_guistatus(depcheck)

%define parameters for figure position
figwidth = 600;
figheight = 450;
fsize = get(0,'DefaultTextFontSize') + 3;

%define space between rows and first row location
rowspace = 35;
row = figheight - rowspace*2;

%define locations of column 1 and 2
lcol = 30;
rcol = (figwidth/8)*5;

psyrat_instgui = findobj('Tag','psyrat_instgui');

if isempty(psyrat_instgui)

    %create the gui
    psyrat_instgui= psyrat_newfigure('unit','pix','Visible','off',...
      'position',[400 400 figwidth figheight],...
      'menub','no',...
      'name','Installation Summary',...
      'numbertitle','off',...
      'resize','off');

    movegui(psyrat_instgui,'center');
    
end

%Print the name of the gui
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize+4,...
    'HorizontalAlignment','center',...
    'String','Installation Status',...
    'Position',[0 row figwidth 25]);     

row = row - rowspace*2;

%CLI status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String','Command Line Tools',...
    'Position', [lcol row figwidth/3 25]);  

if depcheck.CLT == 0
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Not Installed',...
        'Position', [rcol row figwidth/4 25]);  
elseif depcheck.CLT == 1
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Installed',...
        'Position', [rcol row figwidth/4 25]);  
end

row = row - rowspace;

%CmdStan status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String','CmdStan Files',...
    'Position', [lcol row figwidth/3 25]);  

if depcheck.cmdstan == 0
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Not Installed',...
        'Position', [rcol row figwidth/4 25]);  
elseif depcheck.cmdstan == 1
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Installed',...
        'Position', [rcol row figwidth/4 25]);  
end

row = row - rowspace;

%CmdStan build status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String','CmdStan Build',...
    'Position', [lcol row figwidth/3 25]);  

if depcheck.cmdbuild == 0
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Not Built',...
        'Position', [rcol row figwidth/4 25]);  
elseif depcheck.cmdbuild == 1
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Built',...
        'Position', [rcol row figwidth/4 25]);  
end

row = row - rowspace;

%Matlab Process Manager status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String','Matlab Process Manager',...
    'Position', [lcol row figwidth/3 25]);  

if depcheck.mpm == 0
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Not Installed',...
        'Position', [rcol row figwidth/4 25]);  
elseif depcheck.mpm == 1
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Installed',...
        'Position', [rcol row figwidth/4 25]);  
end

row = row - rowspace;

%mstan status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String','Matlab Stan',...
    'Position', [lcol row figwidth/3 25]);  

if depcheck.mstan == 0
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Not Installed',...
        'Position', [rcol row figwidth/4 25]);  
elseif depcheck.mstan == 1
    uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
        'String','Installed',...
        'Position', [rcol row figwidth/4 25]);  
end

row = row - rowspace*2;

%mstan status
uicontrol(psyrat_instgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','center',...
    'String','Installation may take a while...',...
    'Position',[0 row figwidth 25]);

%make sure the gui is displayed if it has not been shown. Tag the gui as
%well
if strcmp(get(psyrat_instgui,'Visible'),'off')
    set(psyrat_instgui,'Visible','on');
    
    %tag gui
    psyrat_instgui.Tag = 'psyrat_instgui';
end

%pause for the gui to be displayed
pause(.02);

end
