classdef PsyRATCmdStanDependencySetup
    % Resolve integration-test dependencies from the active PsyRAT installation.
    % Readiness requires the MATLAB providers bundled with this project.
    % CmdStan uses the same explicit selectors and managed readiness as a fit.

    methods (Static)
        function cmdstanRoot = configure(testCase,projectRoot)
            if nargin < 2
                projectRoot = localResolveProjectRoot(testCase);
            end
            [paths,overrides] = localProviderPaths(projectRoot);
            [cmdstanRoot,detail] = localFindReady(projectRoot,paths,overrides,'-begin');
            testCase.assumeTrue(~isempty(cmdstanRoot),detail);

            if isa(testCase,'matlab.unittest.TestCase')
                originalPath = path;
                testCase.addTeardown(@() path(originalPath));
            end
            localActivate(projectRoot,paths,'-begin');
        end

        function paths = resolvePaths(projectRoot)
            [paths,overrides] = localProviderPaths(projectRoot);
            % Fill missing path entries without hiding an active shadow.
            paths.cmdstan = localFindReady(projectRoot,paths,overrides,'-end');
        end
    end
end

function [home,detail] = localFindReady(projectRoot,paths,overrides,position)
home = '';
for k = 1:size(overrides,1)
    name = overrides{k,1};
    selected = getenv(name);
    expected = overrides{k,2};
    if ~isempty(selected) && ~localMatchesBundle(selected,expected)
        detail = sprintf('%s=%s. PsyRAT requires the bundled MATLAB dependency at %s.', ...
            name,selected,expected);
        return;
    end
end

originalPath = path;
restore = onCleanup(@() path(originalPath)); %#ok<NASGU>
localActivate(projectRoot,paths,position);
[home,~,~,detail] = psyrat_locate_ready_cmdstan();
end

function matched = localMatchesBundle(selected,expected)
matched = isfolder(selected) && isfolder(expected);
if matched && usejava('jvm')
    matched = strcmp(char(java.io.File(selected).getCanonicalPath()), ...
        char(java.io.File(expected).getCanonicalPath()));
elseif matched
    matched = strcmp(selected,expected);
end
end

function localActivate(projectRoot,paths,position)
addpath(fullfile(projectRoot,'subroutines','installation'), ...
    fullfile(projectRoot,'subroutines','importworkflow'),'-begin');
for folder = {paths.mpm,paths.matlabstan}
    if isempty(folder{1})
        continue;
    end
    candidates = strsplit(genpath(folder{1}),pathsep);
    candidates = candidates(~cellfun('isempty',candidates));
    if strcmp(position,'-end')
        candidates = setdiff(candidates,strsplit(path,pathsep),'stable');
    end
    if ~isempty(candidates)
        addpath(candidates{:},position);
    end
end
end

function [paths,overrides] = localProviderPaths(projectRoot)
bundle = fullfile(projectRoot,'bundled_dependents');
mpm = fullfile(bundle,'MatlabProcessManager-0.5.1');
stan = fullfile(bundle,'MatlabStan-2.15.1.0');
overrides = {'PSYRAT_TEST_MPM_PATH',mpm; 'PSYRAT_TEST_MATLABSTAN_PATH',stan};
paths = struct('mpm',getenv(overrides{1,1}),'matlabstan',getenv(overrides{2,1}));

% Prefer both bundled providers. Keep discovery of other directories for
% callers inspecting provider locations when the bundle is absent.
roots = localDependentRoots();
if isempty(paths.mpm)
    paths.mpm = localFirstExisting({mpm});
end
if isempty(paths.mpm)
    paths.mpm = localFirstByPattern( ...
        localPatternsUnder(roots,'MatlabProcessManager-*'));
end
if isempty(paths.matlabstan)
    paths.matlabstan = localFirstExisting({stan});
end
if isempty(paths.matlabstan)
    paths.matlabstan = localFirstByPattern( ...
        localPatternsUnder(roots,'MatlabStan-*'));
end
end

function projectRoot = localResolveProjectRoot(testCase)
projectRoot = '';

if nargin > 0 && ~isempty(testCase)
    % Some MATLAB versions restrict calling helper methods on TestCase
    % objects from external utility classes. Use best-effort probing and
    % fall back to this file's location if access is restricted.
    if ismethod(testCase,'projectRoot')
        try
            projectRoot = testCase.projectRoot();
        catch
            projectRoot = '';
        end
    end
end

if isempty(projectRoot) || ~isfolder(projectRoot)
    thisFile = mfilename('fullpath');
    % tests/helpers/PsyRATCmdStanDependencySetup.m -> project root
    projectRoot = fileparts(fileparts(fileparts(thisFile)));
end
end

function out = localFirstExisting(candidates)
out = '';
for i = 1:numel(candidates)
    if isfolder(candidates{i})
        out = candidates{i};
        return;
    end
end
end

function out = localFirstByPattern(patterns)
out = '';
for i = 1:numel(patterns)
    hits = dir(patterns{i});
    hits = hits([hits.isdir]);
    hits = hits(~ismember({hits.name}, {'.', '..'}));
    if isempty(hits)
        continue;
    end
    %Reverse LEXICAL order, which is NOT a version sort. sort() accepts only ONE
    %argument for a cell array of char, so the 'descend' flag this line used to
    %pass errored outright ("Only one input argument is supported for cell
    %arrays"). That went unnoticed because the exact-path tier above always
    %answered first on the maintainer's machine and this branch was never
    %reached; making the search home-relative reaches it. Sort ascending, then
    %reverse.
    %
    [~, order] = sort({hits.name});
    order = fliplr(order(:)');
    for j = order
        candidate = fullfile(hits(j).folder, hits(j).name);
        if isfolder(candidate)
            out = candidate;
            return;
        end
    end
end
end

function d = localHomeDir()
%User home directory. HOME is set on macOS/Linux and normally on Windows too;
%when it is not, derive it from userpath, whose factory default is
%<home>/Documents/MATLAB (macOS/Linux) or <home>\Documents\MATLAB (Windows), so
%two fileparts steps recover the home directory. MATLAB does not expand '~' in
%isfolder/dir, so the literal tilde is only a last resort that fails closed.
d = getenv('HOME');
if isempty(d)
    d = getenv('USERPROFILE');
end
if isempty(d)
    up = userpath();
    if ~isempty(up)
        up = strsplit(up, pathsep);
        candidate = fileparts(fileparts(up{1}));
        if ~isempty(candidate) && isfolder(candidate)
            d = candidate;
        end
    end
end
if isempty(d)
    d = '~';
end
end

function roots = localDependentRoots()
%Parent folders that may contain CmdStan / MatlabStan / MatlabProcessManager,
%searched in order. PSYRAT_DEPENDENTS lets a machine whose layout matches none
%of the home-relative conventions point the suite at its own folder without
%editing this file. The remaining entries are the layouts this project has used,
%expressed relative to the home directory rather than to one account.
roots = {};

envRoot = getenv('PSYRAT_DEPENDENTS');
if ~isempty(envRoot)
    roots{end+1,1} = envRoot;
end

h = localHomeDir();
roots{end+1,1} = fullfile(h, 'Documents', 'MATLAB', 'PsyRATDependents');
roots{end+1,1} = fullfile(h, 'Documents', 'Documents_MacStudio', 'MATLAB', ...
    'ERPToolboxes', 'PsyRATDependents');
roots{end+1,1} = fullfile(h, 'Documents', 'Documents_MacStudio', 'MATLAB', ...
    'ERPToolboxes', 'ERADependents');
end

function patterns = localPatternsUnder(roots, leaf)
%Expand a set of root folders into dir() patterns for one dependent, preserving
%the root order so the caller's precedence is the root precedence.
patterns = cell(numel(roots),1);
for i = 1:numel(roots)
    patterns{i} = fullfile(roots{i}, leaf);
end
end
