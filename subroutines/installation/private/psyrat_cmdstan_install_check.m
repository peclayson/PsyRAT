function [ok,detail,receipt,root] = psyrat_cmdstan_install_check(candidate,phase)
% Check the runtime at its final path. The installer uses the same checks
% while the pending marker still blocks public discovery.
ok = false;
receipt = struct();
root = '';
detail = 'CmdStan readiness requires an absolute directory and MATLAB with Java.';
if isstring(candidate) && isscalar(candidate) && ~ismissing(candidate)
    candidate = char(candidate);
end
if ~usejava('jvm') || ~ischar(candidate) || ~isrow(candidate) || isempty(candidate)
    return;
end

try
    location = java.io.File(char(candidate));
    if ~location.isAbsolute() || ~location.isDirectory()
        return;
    end
    root = char(location.getCanonicalPath());
    pending = local_exists(fullfile(root,'.psyrat-build-pending'));
    managed = local_exists(fullfile(root,'.psyrat-managed-install'));
    record = fullfile(root,'.psyrat-install-receipt.json');
    building = strcmp(phase,'verify-build');
    inspecting = strcmp(phase,'migration-source');
    if pending && ~building
        detail = 'This guided CmdStan build did not complete. Choose a new installation folder.';
        return;
    end
    if building && (~pending || ~managed || local_exists(record))
        detail = 'The managed installation is not in its expected pending state.';
        return;
    end
    if inspecting && (managed || local_exists(record))
        detail = 'A managed installation or receipt remnant cannot qualify as an external migration source.';
        return;
    end

    pin = mstan.cmdstan_release_pin();
    checks = [pin.sources; {pin.stanc, pin.stanc_sha256}; local_install_source_pins()];
    for k = 1:size(checks,1)
        file = fullfile(root,checks{k,1});
        detail = sprintf('Missing or changed official release file %s.',checks{k,1});
        if ~local_file(file) || ~strcmp(psyrat_hash_file(file),checks{k,2})
            return;
        end
    end

    if managed || local_exists(record)
        detail = 'The managed build has unexpected Make overrides.';
        if local_exists(fullfile(root,'make','local'))
            return;
        end
        if ~building
            detail = 'The managed build has no valid installation receipt. Choose a new installation folder.';
            if ~managed || ~local_file(record)
                return;
            end
            bytes = java.nio.file.Files.readAllBytes(java.io.File(record).toPath());
            receipt = jsondecode(native2unicode(reshape(typecast(bytes,'uint8'),1,[]),'UTF-8'));
            if ~isstruct(receipt) || ~isscalar(receipt) || ...
                    ~all(isfield(receipt,{'schema','version','archive_sha256','root','files'})) || ...
                    ~isequal(receipt.schema,1) || ~strcmp(receipt.version,pin.version) || ...
                    ~strcmp(receipt.archive_sha256,pin.archive_sha256) || ~strcmp(receipt.root,root) || ...
                    ~isstruct(receipt.files) || isempty(receipt.files) || ...
                    ~all(isfield(receipt.files,{'path','sha256'}))
                return;
            end
        end
    end

    [products,summary] = local_build_products();
    for k = 1:numel(products)
        detail = sprintf('Missing, empty or redirected CmdStan build product %s.',products{k});
        if ~local_file(fullfile(root,products{k}))
            return;
        end
    end

    % An unrecorded summary from another release can print identical
    % help. Compiler discovery remains available for diagnostics only.
    if ~building && ~managed
        stale = local_stale_product(root,summary);
        if ~isempty(stale)
            detail = sprintf('CmdStan build product %s predates its input. Rebuild CmdStan.',stale);
            return;
        end
        if inspecting
            if ~ispc
                executables = {pin.stanc,summary,fullfile('bin','print'),fullfile('bin','diagnose')};
                for k = 1:numel(executables)
                    if ~java.io.File(fullfile(root,executables{k})).canExecute()
                        detail = sprintf('External build product %s is not executable.',executables{k});
                        return;
                    end
                end
            end
            ok = true;
            detail = ['This external folder can be used as the source selection for a separate verified build. ' ...
                'Its existing executables have not been authenticated or run.'];
        else
            detail = ['Cannot verify the origin of stansummary and the runtime without an installation receipt. ' ...
                'Keep this directory and use guided installation to build a verified copy in a new folder.'];
        end
        return;
    end

    if ispc && (building || managed)
        installedDll = fullfile('bin','tbb.dll');
        tbb = fullfile('stan','lib','stan_math','lib','tbb','tbb.dll');
        detail = 'The TBB DLL alongside stansummary does not match the built runtime.';
        if ~local_file(fullfile(root,installedDll)) || ...
                ~strcmp(psyrat_hash_file(fullfile(root,installedDll)),psyrat_hash_file(fullfile(root,tbb)))
            return;
        end
        products{end+1} = installedDll;
    end
    if building
        products = [products; local_stock_headers(root)];
        files = struct('path',products,'sha256',cell(size(products)));
        for k = 1:numel(files)
            files(k).sha256 = psyrat_hash_file(fullfile(root,files(k).path));
        end
        receipt = struct('schema',1,'version',pin.version,'archive_sha256',pin.archive_sha256, ...
            'root',root,'files',files);
    elseif managed
        % Bind the originally built products. Additional PCH files for
        % other compiler versions or threading modes may appear later.
        tracked = {receipt.files.path}';
        detail = 'The managed build has an incomplete or unexpected receipt inventory.';
        if ~all(ismember(products,tracked)) || numel(unique(tracked)) ~= numel(tracked)
            return;
        end
        extras = tracked(~ismember(tracked,products));
        allowed = local_stock_headers(root);
        if ~all(ismember(extras,allowed))
            return;
        end
        for k = 1:numel(receipt.files)
            entry = receipt.files(k);
            file = fullfile(root,entry.path);
            detail = sprintf('Recorded CmdStan build product %s has changed.',entry.path);
            if ~local_file(file) || ~strcmp(psyrat_hash_file(file),entry.sha256)
                return;
            end
        end
    end

    if building
        % The ordinary compiler predicate rejects pending roots. Verify
        % exactly the same bytes and banner here without exposing the root.
        detail = 'The compiler failed its final startup check at the installation path.';
        [ran,output] = local_probe(root,pin.stanc,'--version');
        if ~ran || ~strcmp(mstan.cmdstan_banner_version(0,output),pin.version)
            return;
        end
    else
        detail = 'The compiler failed its final startup check at the installation path.';
        if isempty(mstan.cmdstan_pin(root))
            return;
        end
    end

    detail = 'stansummary failed its startup check or returned help for a different utility.';
    if ispc && ~managed
        detail = [detail ' Ensure this CmdStan installation supplies TBB on the Windows PATH.'];
    end
    [ran,output] = local_probe(root,summary,'--help');
    helpFragments = {'Allowed options','--autocorr','--csv_filename', ...
        '--include_param','--percentiles','--sig_figs','Sampler csv files'};
    if ~ran || ~all(cellfun(@(fragment) contains(output,fragment),helpFragments))
        return;
    end
    ok = true;
    detail = '';
catch err
    detail = sprintf('%s (%s)',detail,err.message);
end
end

function checks = local_install_source_pins()
% Additional source identities from the same pinned 2.40.0 archive.
checks = {
    'stan/lib/stan_math/make/dependencies','2bd49057b001101735e39ab8d0e6bb37aedf151abb5d481f939750c350578472';
    'src/cmdstan/command.hpp','4114d389cf80acf5ebe6944029e5124597f1a309963c5034dcd1afb65cc7f659';
    'src/cmdstan/main.cpp','fab2b0b1ad9f05bafcba95e3b2904a0ac44ad4fcb1096073f6dcb63d6ee84e34';
    'src/cmdstan/stansummary.cpp','a087fe3695dcd86dff749ceeb0325961f15ea87466625eb5c42341b676c914e7';
    'src/cmdstan/stansummary_helper.hpp','6e98b8ea74fdb2f5e75a2bb6b5d0b5c74da666e0794ef8d21a0164d59ab3656c';
    'make/command','72cd78f9b752b16f33ef02aef4530d67327cd56a0a183e2513f52b153bba665e';
    'stan/src/stan/model/model_header.hpp','61c67aa2043dcb4e009b108aa0220c80050194696b0304d69ae6dab3b43494da';
    'stan/lib/stan_math/make/compiler_flags','dc657a2520e9a841a1d3ab6e5af27372ea422d23322154d4d249ec043fa149fe';
    'stan/lib/stan_math/make/libraries','89ff749e871b9ce44454cb34803757c3ab8dc6a266042ab3275cb231a8e1c592'};
checks(:,1) = strrep(checks(:,1),'/',filesep);
end

function [products,summary] = local_build_products()
suffix = '';
tbb = fullfile('stan','lib','stan_math','lib','tbb');
if ispc
    suffix = '.exe';
    runtime = {'tbb.dll'};
elseif ismac
    runtime = {'libtbb.dylib'; 'libtbbmalloc.dylib'; 'libtbbmalloc_proxy.dylib'};
else
    runtime = {'libtbb.so.2'};
end
utilities = {'stansummary'; 'print'; 'diagnose'};
summary = fullfile('bin',['stansummary' suffix]);
sundials = fullfile('stan','lib','stan_math','lib','sundials_6.1.1','lib');
products = [
    {fullfile('src','cmdstan','main.o'); fullfile('src','cmdstan','main.d')};
    cellfun(@(name) fullfile('bin',[name suffix]),utilities,'UniformOutput',false);
    cellfun(@(name) fullfile('bin','cmdstan',[name '.o']),utilities,'UniformOutput',false);
    cellfun(@(name) fullfile(tbb,name),runtime,'UniformOutput',false);
    cellfun(@(name) fullfile(sundials,['libsundials_' name '.a']), ...
        {'nvecserial';'cvodes';'idas';'kinsol'}, 'UniformOutput',false)];
end

function files = local_stock_headers(root)
parent = fullfile('stan','src','stan','model','model_header.hpp.gch');
headers = dir(fullfile(root,parent,'model_header_*.hpp.gch'));
files = {};
for k = 1:numel(headers)
    name = headers(k).name;
    % Only the serial host's default representation, when Make uses PCH.
    if isempty(regexp(name,'^model_header_[0-9]+_[0-9]*\.hpp\.gch$','once'))
        continue;
    end
    dep = strrep(name,'.hpp.gch','.d');
    % A build creates the PCH. Make can defer its dependency file
    % until the first model target. Never invent a receipt for it.
    pair = {fullfile(parent,name)};
    if local_exists(fullfile(root,parent,dep))
        pair{end+1,1} = fullfile(parent,dep);
    end
    for kFile = 1:numel(pair)
        if ~local_file(fullfile(root,pair{kFile}))
            error('CmdStan:headerProduct','Missing or redirected precompiled header product %s.', ...
                pair{kFile});
        end
    end
    files = [files; pair]; %#ok<AGROW>
end
end

function stale = local_stale_product(root,summary)
[~,~,suffix] = fileparts(summary);
target = {fullfile('src','cmdstan','main.o'); fullfile('bin','cmdstan','stansummary.o'); summary; ...
    fullfile('bin',['print' suffix]); fullfile('bin',['diagnose' suffix])};
input = {fullfile('src','cmdstan','main.cpp'); fullfile('src','cmdstan','stansummary.cpp'); ...
    fullfile('bin','cmdstan','stansummary.o'); fullfile('bin','cmdstan','print.o'); ...
    fullfile('bin','cmdstan','diagnose.o')};
stale = '';
for k = 1:numel(target)
    if java.io.File(fullfile(root,target{k})).lastModified() < ...
            java.io.File(fullfile(root,input{k})).lastModified()
        stale = target{k};
        return;
    end
end
end

function ok = local_file(pathname)
file = java.io.File(pathname);
ok = file.isFile() && file.length() > 0 && strcmp(char(file.getCanonicalPath()),pathname);
end

function found = local_exists(pathname)
options = javaArray('java.nio.file.LinkOption',1);
options(1) = java.nio.file.LinkOption.NOFOLLOW_LINKS;
found = java.nio.file.Files.exists(java.io.File(pathname).toPath(),options);
end

function [ok,output] = local_probe(root,program,arg)
argv = mstan.cmdstan_child_argv({fullfile(root,program),arg});
builder = java.lang.ProcessBuilder(argv);
builder.directory(java.io.File(root));
builder.redirectErrorStream(true);
environment = builder.environment();
if ~ispc
    environment.remove('LD_PRELOAD');
    environment.remove('DYLD_INSERT_LIBRARIES');
    environment.remove('DYLD_LIBRARY_PATH');
    environment.remove('DYLD_FALLBACK_LIBRARY_PATH');
end
child = builder.start();
stop = onCleanup(@() child.destroyForcibly()); %#ok<NASGU>
ok = false;
output = '';
seconds = javaMethod('valueOf','java.util.concurrent.TimeUnit','SECONDS');
if ~child.waitFor(int64(10),seconds) || child.exitValue() ~= 0
    return;
end
scanner = java.util.Scanner(child.getInputStream());
closeOutput = onCleanup(@() scanner.close()); %#ok<NASGU>
scanner.useDelimiter('\A');
if scanner.hasNext()
    output = char(scanner.next());
    ok = true;
end
end
