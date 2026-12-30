function version = cmdstan_banner_version(status, banner)
% Recognize a version only from a successful, complete stanc banner.
version = '';
if ~isscalar(status) || status ~= 0
    return;
end
match = regexp(strtrim(banner), ...
    '^stanc3 v([0-9]+\.[0-9]+\.[0-9]+)(?: \((?:Unix|Win32|Windows|Cygwin)\))?$', ...
    'tokens','once');
if ~isempty(match)
    version = match{1};
end
end
