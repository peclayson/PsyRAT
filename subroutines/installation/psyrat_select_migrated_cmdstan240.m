function selected = psyrat_select_migrated_cmdstan240(installed,source,selector)
%PSYRAT_SELECT_MIGRATED_CMDSTAN240 Use the verified copy for this session.
% source and selector identify the guided workflow's previous selection.
% Existing environment and MATLAB path settings are retained on failure.
if ~any(strcmp(selector,{'','STAN_HOME','CMDSTAN_HOME','CMDSTAN'}))
    error('CmdStan:migrationSelector','This active CmdStan selector cannot be changed by migration.');
end
[eligible,detail,source] = psyrat_cmdstan_external_build(source);
if ~eligible
    error('CmdStan:migrationSource','%s',detail);
end
location = java.io.File(char(installed));
if ~location.isAbsolute() || ~location.isDirectory()
    error('CmdStan:installedSelection','The new CmdStan installation must be an existing absolute directory.');
end
installed = char(location.getCanonicalPath());
installedPath = java.io.File(installed).toPath();
sourcePath = java.io.File(source).toPath();
if installedPath.startsWith(sourcePath) || sourcePath.startsWith(installedPath)
    error('CmdStan:migrationDestination','The selected copy must be separate from the original CmdStan folder.');
end

% The verified copy can appear in auto-discovery before it is selected.
% Ignore that one path when checking the former source. Explicit selectors
% and any other discoveries retain their normal precedence.
[previousSource,~,~,~,previousSelector] = psyrat_locate_cmdstan('passive',installed);
if ~strcmp(previousSource,source) || ~strcmp(previousSelector,selector)
    error('CmdStan:migrationSelector', ...
        'The CmdStan selection changed during migration. Select the new managed copy explicitly.');
end
[ready,detail] = psyrat_cmdstan_install_ready(installed);
if ~ready
    error('CmdStan:installedSelection','%s',detail);
end
if isempty(selector)
    selector = 'STAN_HOME';
end
previousValue = getenv(selector);
try
    setenv(selector,installed);
    [selected,~,~,detail,activeSelector] = psyrat_locate_ready_cmdstan();
    if ~strcmp(selected,installed) || ~strcmp(activeSelector,selector)
        error('CmdStan:installedSelection','%s',detail);
    end
catch failure
    setenv(selector,previousValue);
    rethrow(failure);
end
end
