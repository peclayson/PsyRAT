function installed = psyrat_migrate_cmdstan240(candidate,parent,archivePath)
%PSYRAT_MIGRATE_CMDSTAN240 Build a side-by-side copy from the official release.
% The external tree supplies no sources, products, build options or tools.
% parent must exist and be outside the external root. An optional official
% archive path enables offline migration. This function changes no selector.
if nargin < 3
    archivePath = '';
end
[eligible,detail,source] = psyrat_cmdstan_external_build(candidate);
if ~eligible
    error('CmdStan:migrationSource','%s',detail);
end
parent = char(parent);
location = java.io.File(parent);
if ~location.isAbsolute() || ~location.isDirectory()
    error('CmdStan:installDirectory','The installation parent must be an existing absolute directory.');
end
if ~isempty(archivePath) && ~java.io.File(char(archivePath)).isAbsolute()
    error('CmdStan:archivePin','Use an absolute path to the official CmdStan archive.');
end

canonicalParent = char(location.getCanonicalPath());
parentPath = java.io.File(canonicalParent).toPath();
sourcePath = java.io.File(source).toPath();
pin = mstan.cmdstan_release_pin();
targetPath = parentPath.resolve(['cmdstan-' pin.version]);
if parentPath.startsWith(sourcePath) || sourcePath.startsWith(targetPath)
    error('CmdStan:migrationDestination', ...
        'Choose a separate installation location outside the existing CmdStan folder.');
end

% The installer deliberately inherits the platform toolchain PATH. Reject
% an explicit original-tree directory before any installer child can start.
entries = strsplit(getenv('PATH'),pathsep,'CollapseDelimiters',false);
for k = 1:numel(entries)
    entry = java.io.File(entries{k});
    if ~entry.isAbsolute()
        entry = java.io.File(fullfile(pwd,entries{k}));
    end
    entryPath = java.io.File(char(entry.getCanonicalPath())).toPath();
    if entryPath.startsWith(sourcePath)
        error('CmdStan:migrationToolchain', ...
            'Remove directories inside the original CmdStan folder from PATH before building the copy.');
    end
end

installed = psyrat_install_cmdstan240(canonicalParent,archivePath);
end
