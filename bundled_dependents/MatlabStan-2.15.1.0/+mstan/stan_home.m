function [home, version, ranok, detail, selector, state] = stan_home(mode,exclude)
% Resolve the one approved installation for startup and fitting.
%
% The first set environment variable is authoritative. Its value must name
% an absolute CmdStan root. Without it, check exact managed directories and
% CmdStan roots on the MATLAB path. Distinct matches require an explicit pin.
% Pass 'passive' to locate pinned compiler files without running them. An
% optional canonical path can exclude the newly built copy from discovery
% while rechecking the prior source. Explicit selectors remain authoritative.

if nargin < 1
    mode = 'probe';
end
if nargin < 2
    exclude = '';
elseif ~strcmp(mode,'passive')
    error('CmdStan:pinMode','Only passive discovery can exclude a newly built copy.');
end
home = '';
version = '';
ranok = false;
selector = '';
state = 'unavailable';
pin = mstan.cmdstan_release_pin();
detail = sprintf('No pinned CmdStan %s installation was found.',pin.version);
names = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'};
for k = 1:numel(names)
    value = getenv(names{k});
    if ~isempty(value)
        selector = names{k};
        [home,version,ranok,detail] = mstan.cmdstan_pin(value,mode);
        if isempty(home)
            state = 'invalidpin';
            detail = sprintf('%s=%s. %s',selector,value,detail);
        else
            state = 'ok';
        end
        return;
    end
end

if ~usejava('jvm')
    detail = 'The CmdStan version pin requires MATLAB with Java enabled.';
    return;
end
user = char(java.lang.System.getProperty('user.home'));
candidates = {};
if ~isempty(user)
    name = ['cmdstan-' pin.version];
    candidates = {fullfile(user,'Documents','MATLAB','PsyRATDependents',name), ...
        fullfile(user,'Documents','PsyRATDependents',name), ...
        fullfile(user,'MATLAB','PsyRATDependents',name),fullfile(user,name)};
end
entries = strsplit(path,pathsep);
for k = 1:numel(entries)
    entry = entries{k};
    if java.io.File(entry).isAbsolute() && isfile(fullfile(entry,'runCmdStanTests.py'))
        candidates{end+1} = entry; %#ok<AGROW>
    end
end
checked = {};
for k = 1:numel(candidates)
    entry = java.io.File(candidates{k});
    if ~entry.isDirectory()
        continue;
    end
    root = char(entry.getCanonicalPath());
    if strcmp(root,exclude) || any(strcmp(checked,root))
        continue;
    end
    checked{end+1} = root; %#ok<AGROW>
    [matched,found,executed,problem] = mstan.cmdstan_pin(root,mode);
    if isempty(matched)
        if isempty(home)
            detail = problem;
            ranok = executed;
        end
        continue;
    end
    if ~isempty(home)
        detail = sprintf(['Multiple pinned CmdStan installations were found (%s and %s). ' ...
            'Set STAN_HOME to the one to use.'],home,matched);
        home = '';
        version = '';
        ranok = false;
        state = 'ambiguous';
        return;
    end
    home = matched;
    version = found;
    ranok = executed;
    detail = '';
    state = 'ok';
end
end
