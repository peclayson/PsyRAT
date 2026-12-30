function home = psyrat_install_cmdstan240(parent,archivePath)
% Verify the source privately. Build it under the final absolute path so
% the linked TBB library and precompiled headers remain in place. Supply
% the official archive path to install offline. The parent must exist.
if nargin < 2
    archivePath = '';
end
if ~isfolder(parent)
    error('CmdStan:installDirectory','The installation parent must exist: %s.',parent);
end
if ~isempty(archivePath)
    archivePath = char(java.io.File(char(archivePath)).getCanonicalPath());
end

pin = mstan.cmdstan_release_pin();
name = ['cmdstan-' pin.version];
parent = char(java.io.File(parent).getCanonicalPath());
target = fullfile(parent,name);
lock = [target '.psyrat-install'];
if ~java.io.File(lock).mkdir()
    error('CmdStan:installBusy', ...
        ['Could not reserve the installation path %s. Another installation is running, or an ' ...
        'earlier one was interrupted. How to fix: if no other MATLAB is installing CmdStan, ' ...
        'delete the folder %s if it exists, and try again.'],target,lock);
end
unlock = onCleanup(@() rmdir(lock)); %#ok<NASGU>
if local_exists(target)
    error('CmdStan:installExists', ...
        'An entry already exists at %s. Choose a new install folder.',target);
end
stage = tempname(parent);
if ~java.io.File(stage).mkdir()
    error('CmdStan:installStaging','Could not create private staging in %s.',parent);
end
cleanup = onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>

url = sprintf('https://github.com/stan-dev/cmdstan/releases/download/v%s/%s.tar.gz', ...
    pin.version,name);
source = fullfile(stage,name);
local_prepare(stage,source,url,pin,archivePath);

% A moved binary may retain an absolute path into a deleted staging
% directory. Move only source, and refuse this root until checks succeed.
marker = '.psyrat-build-pending';
if ~java.io.File(fullfile(source,marker)).mkdir() || ...
        ~java.io.File(fullfile(source,'.psyrat-managed-install')).mkdir()
    error('CmdStan:installStaging','Could not mark the pending build.');
end
noOptions = javaArray('java.nio.file.CopyOption',0);
java.nio.file.Files.move(java.io.File(source).toPath(),java.io.File(target).toPath(),noOptions);
local_build(target,pin);
[ready,detail,receipt] = psyrat_cmdstan_install_check(target,'verify-build');
if ~ready
    error('CmdStan:finalVerification','CmdStan in %s is still pending. %s Choose a new folder to retry.', ...
        target,detail);
end
local_write_receipt(target,receipt);
% This is the last state change. Any failure above leaves the pending
% marker and the target in place. No verification takes place after it.
rmdir(fullfile(target,marker));
home = target;
end

function local_prepare(stage,source,url,pin,archivePath)
original = cd(stage);
restore = onCleanup(@() cd(original)); %#ok<NASGU>
archive = fullfile(stage,'cmdstan.tar.gz');
if isempty(archivePath)
    websave(archive,url);
else
    if ~isfile(archivePath)
        error('CmdStan:archivePin','The offline CmdStan archive could not be found: %s.',archivePath);
    end
    [copied,message] = copyfile(archivePath,archive);
    if ~copied
        error('CmdStan:archiveCopy','Could not stage the offline archive. %s',message);
    end
end
psyrat_verify_cmdstan_archive(archive);
if ispc
    untar(archive,stage);
else
    tarOptions = getenv('TAR_OPTIONS');
    restoreTar = onCleanup(@() setenv('TAR_OPTIONS',tarOptions));
    setenv('TAR_OPTIONS','');
    if system('tar -x -z -f cmdstan.tar.gz') ~= 0
        error('CmdStan:unpackFailed','Could not unpack the verified CmdStan release.');
    end
    clear restoreTar
end
asset = fullfile(source,pin.asset);
if ~isfile(asset) || ~strcmp(psyrat_hash_file(asset),pin.stanc_sha256)
    error('CmdStan:compilerAsset','The verified release compiler is missing or changed after unpacking.');
end

% Install the archive compiler before Make can choose a download rule. On
% Unix the release file needs executable permissions at its final filename.
stanc = fullfile(source,pin.stanc);
copyfile(asset,stanc);
cd(source);
if ~ispc && system('chmod u+x bin/stanc') ~= 0
    error('CmdStan:compilerPermission','Could not set execute permission on the verified stanc compiler.');
end
[verified,~,~,detail] = mstan.cmdstan_pin(source);
if isempty(verified)
    error('CmdStan:compilerProbe','%s',detail);
end

end

function local_build(target,pin)
original = cd(target);
restore = onCleanup(@() cd(original)); %#ok<NASGU>
% The release build starts without make/local. Suppress inherited Make
% options or injected makefiles and prohibit stanc source/URL overrides.
vars = {'MAKEFLAGS','GNUMAKEFLAGS','MFLAGS','MAKEFILES', ...
    'STAN','MATH','RAPIDJSON','CLI11','TBB','TBB_BIN','TBB_LIB','TBB_INC','TBB_TARGETS', ...
    'TBB_LIBRARIES','SUNDIALS','SUNDIALS_TARGETS','BOOST','EIGEN','STANCFLAGS', ...
    'CMDSTAN_MAIN','CMDSTAN_MAIN_O','PRECOMPILED_HEADERS','PRECOMPILED_MODEL_HEADER', ...
    'STAN_THREADS','STAN_MPI','STAN_OPENCL','STAN_NO_RANGE_CHECKS','STAN_CPP_OPTIMS', ...
    'INC_FIRST','CXX','CC','CPATH','LIBRARY_PATH','CPLUS_INCLUDE_PATH','C_INCLUDE_PATH', ...
    'CPPFLAGS','CXXFLAGS','CXXFLAGS_THREADS','CFLAGS','LDFLAGS','LDLIBS'};
ncores = min(4,max(1,feature('numCores') - 1));
% -o protects the already authenticated compiler from every upstream
% download rule, including on the offline path.
stancTarget = strrep(pin.stanc,filesep,'/');
command = sprintf('make -j%d -o %s STANC3= STANC3_TEST_BIN_URL= build',ncores,stancTarget);
% Empty environment variables suppress Make's ?= defaults on Unix.
% Remove only the fixed names in the child. Never edit the MATLAB process.
if ispc
    prefix = cellfun(@(name) ['set "' name '="'],vars,'UniformOutput',false);
    command = [strjoin(prefix,' && ') ' && ' command];
else
    command = ['/bin/sh -c ''unset ' strjoin(vars,' ') ' && exec ' ...
        mstan.cmdstan_child_command(command) char(39)];
end
if system(command) ~= 0
    error('CmdStan:notbuilt',['The build at %s failed. See the Make output. ' ...
        'Choose a new installation folder to retry.'],target);
end
if ispc
    builtDll = fullfile('stan','lib','stan_math','lib','tbb','tbb.dll');
    [copied,message] = copyfile(builtDll,fullfile('bin','tbb.dll'));
    if ~copied
        error('CmdStan:runtimeCopy','Could not place the built TBB DLL alongside stansummary. %s',message);
    end
end
end

function local_write_receipt(target,receipt)
file = fullfile(target,'.psyrat-install-receipt.json');
staged = tempname(target);
fid = fopen(staged,'w','n','UTF-8');
if fid < 0
    error('CmdStan:installReceipt','Could not open the pending installation receipt for writing.');
end
close = onCleanup(@() fclose(fid));
encoded = jsonencode(receipt);
bytes = unicode2native(encoded,'UTF-8');
if fwrite(fid,bytes,'uint8') ~= numel(bytes)
    error('CmdStan:installReceipt','Could not write the complete installation receipt.');
end
clear close;
% Check the bytes before making the receipt visible. The pending marker
% blocks other users during both this readback and the receipt move.
saved = java.nio.file.Files.readAllBytes(java.io.File(staged).toPath());
saved = typecast(saved,'uint8');
if ~isequal(saved(:),bytes(:))
    error('CmdStan:installReceipt','Could not verify the pending installation receipt.');
end
noOptions = javaArray('java.nio.file.CopyOption',0);
java.nio.file.Files.move(java.io.File(staged).toPath(),java.io.File(file).toPath(),noOptions);
end

function found = local_exists(pathname)
options = javaArray('java.nio.file.LinkOption',1);
options(1) = java.nio.file.LinkOption.NOFOLLOW_LINKS;
found = java.nio.file.Files.exists(java.io.File(pathname).toPath(),options);
end
