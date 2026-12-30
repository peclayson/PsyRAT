function varargout = psyrat_startgate_cache(action, varargin)
%Session store for the launcher's dependency and release verdicts (G91).
%
% [hit, cached, key, why] = psyrat_startgate_cache('lookup')
% psyrat_start may supply the root from the current successful CmdStan pin
% as a second argument to avoid repeating the live probe for its cache key.
% psyrat_startgate_cache('store', key, depvercheck, mincmdstan_ok, ...
%     psyratvercheck, release_status)
% psyrat_startgate_cache('clear')
% rec = psyrat_startgate_cache('get')
%
% psyrat_start verifies CmdStan live on every launch. The store caches the
% other MATLAB dependency and PsyRAT release checks for the current session.
% On lookup it fingerprints the toolbox, canonical CmdStan selection and
% active MATLAB dependencies. A failed or changed fingerprint drops the
% stored record. An optional root argument is the already-verified current
% selection from psyrat_start.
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

%the one session store: [] or a struct with the fields listed under 'get'
persistent store

if nargin < 1 || ~(ischar(action) || (isstring(action) && isscalar(action)))
    error('psyrat_startgate_cache:badAction', ...
        ['psyrat_startgate_cache needs an action. How to fix: call it with ' ...
        '''lookup'', ''store'', ''clear'' or ''get''.']);
end
action = lower(char(action));

switch action
    case 'lookup'
        key = local_fingerprint(varargin{:});
        hit = false;
        cached = [];
        if isempty(store)
            why = 'no earlier check this MATLAB session';
        elseif isempty(key)
            %a fingerprint that could not be built cannot vouch for anything
            store = [];
            why = 'the fingerprint could not be built';
        else
            why = local_first_difference(store.key, key);
            if isempty(why)
                hit = true;
                cached = store;
            else
                %drop the stale record NOW, before the caller reruns the
                %checks: if one of them throws, nothing stale survives
                store = [];
            end
        end
        varargout = {hit, cached, key, why};

    case 'store'
        if numel(varargin) ~= 5
            error('psyrat_startgate_cache:badInput', ...
                ['''store'' takes exactly five inputs. How to fix: pass the ' ...
                'key from ''lookup'', the depvercheck struct, the ' ...
                'minimum-version logical, the release status code and the ' ...
                'release status label.']);
        end
        [key, depvercheck, mincmdstan_ok, psyratvercheck, release_status] = ...
            varargin{:};
        if ~isstruct(depvercheck) || ~(islogical(mincmdstan_ok) || ...
                isnumeric(mincmdstan_ok)) || ~(ischar(release_status) || ...
                (isstring(release_status) && isscalar(release_status)))
            error('psyrat_startgate_cache:badInput', ...
                ['''store'' inputs have the wrong types. How to fix: pass the ' ...
                'depvercheck struct, a logical, the status code and a char label.']);
        end
        %a new store always replaces the old one; an empty key means the
        %fingerprint failed, and nothing may be stored against that
        store = [];
        if isempty(key) || ~isstruct(key)
            return;
        end
        store = struct( ...
            'key', key, ...
            'depvercheck', depvercheck, ...
            'mincmdstan_ok', logical(mincmdstan_ok), ...
            'psyratvercheck', psyratvercheck, ...
            'release_status', char(release_status), ...
            'checked_at', char(datetime('now', 'Format', 'HH:mm:ss')));

    case 'clear'
        store = [];

    case 'get'
        varargout = {store};

    otherwise
        error('psyrat_startgate_cache:badAction', ...
            ['Unknown action ''%s''. How to fix: use ''lookup'', ''store'', ' ...
            '''clear'' or ''get''.'], action);
end

end

% -------------------------------------------------------------------------
% Local helpers
% -------------------------------------------------------------------------

function key = local_fingerprint(cmdstanhome)
%LOCAL_FINGERPRINT The validity key described in the header, or [] on error.
%   Without an already verified root, inspect the selected files without executing them. An error here
%   disables reuse.

key = [];
try
    k = struct();
    k.toolboxroot = fileparts(which('psyrat_start'));
    k.psyratver = psyrat_defineversion;
    if nargin == 0
        cmdstanhome = psyrat_locate_cmdstan('passive');
    end
    if isempty(cmdstanhome)
        return;
    end
    k.cmdstanhome = cmdstanhome;
    stanc = '';
    if ~isempty(k.cmdstanhome)
        %the compiler the version readers run, resolved the way
        %psyrat_detect_cmdstan_version resolves it (.exe on Windows)
        stanc = fullfile(k.cmdstanhome, 'bin', 'stanc');
        if ispc && exist([stanc '.exe'], 'file') == 2
            stanc = [stanc '.exe'];
        end
    end
    k.stanc = local_filestamp(stanc);
    k.matlabstan = which('StanModel.m');
    stamp = '';
    if ~isempty(k.matlabstan)
        stamp = fullfile(fileparts(k.matlabstan), 'PSYRAT_PATCHLEVEL.txt');
    end
    k.stamp = local_filestamp(stamp);
    k.resolver = which('mstan.stan_home');
    k.mpm = which('processManager.m');
    k.mpmstamp = local_filestamp(k.mpm);
    key = k;
catch
    key = [];
end

end

function s = local_filestamp(f)
%LOCAL_FILESTAMP Size and modification time of one file as a char, or
%   'missing' when there is no such file. Both fields, so an in-place rewrite
%   is caught even when the file system's time resolution is coarse. Never
%   NaN: isequal(NaN, NaN) is false and would invalidate on every launch.

s = 'missing';
if isempty(f)
    return;
end
d = dir(f);
if isempty(d) || d(1).isdir
    return;
end
s = sprintf('%d bytes at %.9f', d(1).bytes, d(1).datenum);

end

function why = local_first_difference(stored, current)
%LOCAL_FIRST_DIFFERENCE '' when every key field matches, otherwise a phrase
%   naming the FIRST field that differs, in the order the header lists them.
%   The launcher prints it, so an automatic recheck is announced in words a
%   user can act on rather than as a bare miss.

fields = { ...
    'toolboxroot', 'the toolbox location changed'; ...
    'psyratver',   'the toolbox version changed'; ...
    'cmdstanhome', 'the CmdStan location changed'; ...
    'stanc',       'the CmdStan compiler changed'; ...
    'matlabstan',  'the MatlabStan copy changed'; ...
    'stamp',       'the MatlabStan patch-level stamp changed'; ...
    'resolver',    'the MatlabStan resolver copy changed'; ...
    'mpm',         'the MatlabProcessManager copy changed'; ...
    'mpmstamp',    'the MatlabProcessManager file changed'};

why = '';
if ~isstruct(stored) || ~isstruct(current)
    why = 'the fingerprint changed';
    return;
end
for ii = 1:size(fields, 1)
    f = fields{ii, 1};
    if ~isfield(stored, f) || ~isfield(current, f) || ...
            ~isequal(stored.(f), current.(f))
        why = fields{ii, 2};
        return;
    end
end

end
