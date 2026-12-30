function [home, version, ranok, detail] = cmdstan_pin(candidate,mode)
% Verify one installed CmdStan root and probe its authenticated compiler.
% Default mode also verifies compiler startup. The explicit passive mode
% checks pinned bytes and executable permissions without running a child.

if nargin < 2
    mode = 'probe';
elseif ~(ischar(mode) && any(strcmp(mode,{'probe','passive'})))
    error('CmdStan:pinMode','Use probe or passive for the compiler pin check.');
end
home = '';
version = '';
ranok = false;
detail = 'CmdStan requires an absolute installation directory.';
if isstring(candidate) && isscalar(candidate) && ~ismissing(candidate)
    candidate = char(candidate);
end
if ~ischar(candidate) || ~isrow(candidate) || isempty(candidate) || ~usejava('jvm')
    return;
end
try
    location = java.io.File(candidate);
    if ~location.isAbsolute() || ~location.isDirectory()
        return;
    end
    root = char(location.getCanonicalPath());
    pending = java.io.File(fullfile(root,'.psyrat-build-pending')).toPath();
    options = javaArray('java.nio.file.LinkOption',1);
    options(1) = java.nio.file.LinkOption.NOFOLLOW_LINKS;
    if java.nio.file.Files.exists(pending,options)
        detail = 'This guided CmdStan installation did not complete its build and startup checks.';
        return;
    end
    pin = mstan.cmdstan_release_pin();
    checks = [pin.sources; {pin.stanc, pin.stanc_sha256}];
    for k = 1:size(checks,1)
        relative = checks{k,1};
        filename = fullfile(root,relative);
        detail = sprintf('CmdStan %s requires the official release file %s in %s.', ...
            pin.version,relative,root);
        if ~isfile(filename) || ...
                ~strcmp(char(java.io.File(filename).getCanonicalPath()),filename) || ...
                ~strcmp(psyrat_hash_file(filename),checks{k,2})
            return;
        end
    end

    stanc = fullfile(root,pin.stanc);
    if strcmp(mode,'passive')
        detail = sprintf('The pinned CmdStan compiler is not executable: %s.',stanc);
        if ~ispc && ~java.io.File(stanc).canExecute()
            return;
        end
        home = root;
        version = pin.version;
        detail = '';
        return;
    end
    detail = sprintf('The pinned CmdStan compiler failed its version probe: %s.',stanc);
    argv = mstan.cmdstan_child_argv({stanc,'--version'});
    builder = java.lang.ProcessBuilder(argv);
    builder.directory(java.io.File(root));
    builder.redirectErrorStream(true);
    child = builder.start();
    stop = onCleanup(@() child.destroy()); %#ok<NASGU>
    seconds = javaMethod('valueOf','java.util.concurrent.TimeUnit','SECONDS');
    if ~child.waitFor(int64(10),seconds)
        child.destroyForcibly();
        return;
    end
    status = child.exitValue();
    ranok = (status == 0);
    if ~ranok
        return;
    end

    output = java.util.Scanner(child.getInputStream());
    closeOutput = onCleanup(@() output.close()); %#ok<NASGU>
    output.useDelimiter('\A');
    detail = sprintf('The pinned compiler did not report exactly CmdStan %s: %s.', ...
        pin.version,stanc);
    if ~output.hasNext() || ...
            ~strcmp(mstan.cmdstan_banner_version(status,char(output.next())),pin.version)
        return;
    end
    home = root;
    version = pin.version;
    detail = '';
catch err
    detail = sprintf('%s (%s)',detail,err.message);
end
end
