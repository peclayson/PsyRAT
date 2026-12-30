function [lease,root] = psyrat_gamma_ssrho_build_lock(stanhome,timeout)
%Hold an exclusive build lease for one Gamma 21 CmdStan installation.
%Callers retain LEASE until the synchronous part of stan() returns. ROOT
%is the resolved directory to pass as stan_home. The inert lock file sits
%in the effective home and is never removed, so all holders use one inode.
%An inability to claim a lease stops the build. TIMEOUT is for tests.

% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2
    timeout = 600;
end
install = java.io.File(char(stanhome));
if ~install.isAbsolute()
    install = java.io.File(fullfile(pwd,char(stanhome)));
end
root = char(install.getCanonicalPath());
if ispc
    home = getenv('USERPROFILE');
else
    home = getenv('HOME');
end
if isempty(home)
    home = char(java.lang.System.getProperty('user.home'));
end
homefile = java.io.File(home);
if ~homefile.isAbsolute() || ~homefile.isDirectory()
    error('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'Gamma 21 needs an existing effective home folder for CmdStan build coordination.');
end

folder = java.io.File(char(homefile.getCanonicalPath()),'.psyrat-cmdstan-build-locks');
folderpath = folder.toPath();
if startsWith(char(folder.getPath()),[root filesep],'IgnoreCase',ismac || ispc) || ...
        java.nio.file.Files.isSymbolicLink(folderpath)
    error('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'Gamma 21 needs a build lock directory outside the CmdStan installation at "%s".',char(folder.getPath()));
end
if ~folder.mkdir() && ~folder.isDirectory()
    error('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'Cannot create the Gamma 21 build lock directory at "%s". Check the effective home folder.',char(folder.getPath()));
end

identity = root;
if ismac || ispc
    %Case-insensitive volumes can refer to one installation with two spellings.
    identity = lower(identity);
end
digest = psyrat_gamma_ssrho_sha256(unicode2native(identity,'UTF-8'));
file = java.io.File(folder,['cmdstan-' digest '.lock']);
key = char(file.getPath());
if local_active('has',key)
    local_busy(key);
end

try
    %Exclusive creation returns false for an existing entry without opening
    %it. Refuse a FIFO or other nonregular leaf before a WRITE open can block.
    file.createNewFile();
    nofollow = javaArray('java.nio.file.LinkOption',1);
    nofollow(1) = java.nio.file.LinkOption.NOFOLLOW_LINKS;
    if ~java.nio.file.Files.isRegularFile(file.toPath(),nofollow)
        error('psyrat_gamma_ssrho:buildLockEntry','The lock path must be an ordinary file.');
    end
    options = javaArray('java.nio.file.OpenOption',2);
    options(1) = java.nio.file.StandardOpenOption.WRITE;
    options(2) = java.nio.file.LinkOption.NOFOLLOW_LINKS;
    channel = java.nio.channels.FileChannel.open(file.toPath(),options);
catch err
    error('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'Cannot open the Gamma 21 build lock "%s": %s',key,err.message);
end
close_channel = onCleanup(@() local_close(channel,key));
local_active('add',key);
if channel.size() ~= 0
    error('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'The Gamma 21 build lock file "%s" contains data. Preserve the file and check the lock directory.',key);
end

t = tic;
while true
    try
        held = channel.tryLock(int64(0),int64(1),false);
    catch err
        error('psyrat_gamma_ssrho:buildLockUnavailable', ...
            'Cannot acquire the Gamma 21 build lock "%s": %s',key,err.message);
    end
    if ~isempty(held)
        lease = struct('cleanup',close_channel,'lock',held);
        return
    end
    remaining = timeout - toc(t);
    if remaining <= 0
        local_busy(key);
    end
    pause(min(0.1,remaining));
end
end

function local_busy(key)
error('psyrat_gamma_ssrho:cmdstanBuildBusy', ...
    'The Gamma 21 CmdStan build lock "%s" is busy. Wait for the other build to finish, then rerun.',key);
end

function local_close(channel,key)
try
    channel.close();
catch err
    warning('psyrat_gamma_ssrho:buildLockUnavailable', ...
        'Cannot close the Gamma 21 build lock "%s": %s',key,err.message);
end
local_active('remove',key);
end

function found = local_active(action,key)
%Opening and then closing a second channel for a held inode can drop the
%process's POSIX lock. Detect MATLAB reentry before opening another channel.
persistent active
if ismac || ispc
    key = lower(key);
end
if isempty(active)
    active = {};
end
match = strcmp(active,key);
found = any(match);
switch action
    case 'add'
        active{end+1} = key;
    case 'remove'
        active(match) = [];
end
end
