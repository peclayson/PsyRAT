classdef PsyRATCmdStanDiscoveryFixture
    % Isolated discovery and readiness using real validation and inert probes.
    properties (SetAccess = private)
        Work
        Home
        UserHome
        Project
        StanBundle
        MpmBundle
        ProbeLog
        EventLog
        Selectors = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'}
    end

    methods
        function fixture = PsyRATCmdStanDiscoveryFixture(testCase)
            temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture());
            fixture.Work = char(java.io.File(temporary.Folder).getCanonicalPath());
            fixture.Home = fullfile(fixture.Work,'home');
            fixture.UserHome = fullfile(fixture.Work,'userhome');
            fixture.Project = fullfile(fixture.Work,'project');
            fixture.StanBundle = fullfile(fixture.Project,'bundled_dependents','MatlabStan-2.15.1.0');
            fixture.MpmBundle = fullfile(fixture.Project,'bundled_dependents','MatlabProcessManager-0.5.1');
            fixture.ProbeLog = fullfile(fixture.Work,'probes.txt');
            fixture.EventLog = fullfile(fixture.Work,'events.txt');
            mkdir(fixture.Home);
            mkdir(fixture.UserHome);
            names = [fixture.Selectors, {'HOME','USERPROFILE','PSYRAT_DEPENDENTS', ...
                'PSYRAT_TEST_MATLABSTAN_PATH','PSYRAT_TEST_MPM_PATH','PSYRAT_FIXTURE_DIALOG'}];
            saved = cellfun(@getenv,names,'UniformOutput',false);
            savedPath = path;
            savedFolder = pwd;
            savedHome = char(java.lang.System.getProperty('user.home'));
            testCase.addTeardown(@() localRestore(names,saved,savedPath,savedFolder,savedHome));
            for k = 1:numel(names)
                setenv(names{k},'');
            end
            setenv('HOME',fixture.Home);
            setenv('USERPROFILE',fixture.Home);
            java.lang.System.setProperty('user.home',fixture.UserHome);
            cd(fixture.Work);
            entries = strsplit(path,pathsep);
            for k = 1:numel(entries)
                entry = entries{k};
                if ~isempty(entry) && ~startsWith(entry,matlabroot) && ...
                        (isfile(fullfile(entry,'runCmdStanTests.py')) || ...
                        isfile(fullfile(entry,'processManager.m')) || ...
                        isfile(fullfile(entry,'processState.m')) || ...
                        isfolder(fullfile(entry,'+mstan')))
                    rmpath(entry);
                end
            end

            project = testCase.projectRoot();
            copy = fixture.Project;
            localCopy(project,copy,'bundled_dependents');
            localCopy(project,copy,fullfile('subroutines','installation'));
            localCopy(project,copy,fullfile('subroutines','importworkflow','psyrat_hash_file.m'));
            addpath(fullfile(copy,'subroutines','installation'),'-begin');
            addpath(fullfile(copy,'subroutines','importworkflow'),'-begin');
            fixture.addBundle();

            pin = mstan.cmdstan_release_pin();
            % Match independently hashed synthetic bytes on copied trust tables only.
            template = fullfile(fixture.Work,'hash-template');
            localWrite(template,'pinned fixture bytes');
            digest = psyrat_hash_file(template);
            delete(template);
            pinFile = fullfile(fixture.StanBundle,'+mstan','cmdstan_release_pin.m');
            source = fileread(pinFile);
            for k = 1:size(pin.sources,1)
                source = localReplace(source,pin.sources{k,2},digest);
            end
            localWrite(pinFile,localReplace(source,pin.stanc_sha256,digest));

            compiler = fullfile(fixture.StanBundle,'+mstan','cmdstan_pin.m');
            source = fileread(compiler);
            child = strfind(source,'    argv = mstan.cmdstan_child_argv');
            handler = strfind(source,sprintf('\ncatch err\n'));
            assert(isscalar(child) && isscalar(handler) && child < handler, ...
                'The compiler probe boundary changed.');
            source = [source(1:child-1), sprintf([ ...
                '    [ranok,output] = psyrat_discovery_fixture_probe(root,stanc,''--version'');\n' ...
                '    if ranok && strcmp(mstan.cmdstan_banner_version(0,output),pin.version)\n' ...
                '        home = root; version = pin.version; detail = '''';\n' ...
                '    end\n']), source(handler:end)];
            localWrite(compiler,source);

            install = fullfile(copy,'subroutines','installation','private','psyrat_cmdstan_install_check.m');
            source = fileread(install);
            digests = regexp(source,'''[a-f0-9]{64}''','match');
            assert(numel(digests) == 9,'The additional source inventory changed.');
            for k = 1:numel(digests)
                source = localReplace(source,digests{k},['''' digest '''']);
            end
            needle = 'function [ok,output] = local_probe(root,program,arg)';
            boundary = strfind(source,needle);
            assert(isscalar(boundary),'The summary probe boundary changed.');
            localWrite(install,[source(1:boundary-1), sprintf([ ...
                '%s\n[ok,output] = psyrat_discovery_fixture_probe(root,fullfile(root,program),arg);\nend\n'], ...
                needle)]);
            fixture.installDoubles();
            rehash;
            folder = fullfile(fixture.Project,'subroutines','installation');
            for stub = {'psyrat_installdependents','psyrat_start','questdlg', ...
                    'uigetdir','uiputfile','errordlg','psyrat_discovery_fixture_probe'}
                testCase.assertEqual(which(stub{1}),fullfile(folder,[stub{1} '.m']));
            end
            testCase.assertEqual(which('mstan.cmdstan_release_pin'),pinFile);
            activePin = mstan.cmdstan_release_pin();
            testCase.assertEqual(activePin.stanc_sha256,digest);
            testCase.assertTrue(all(strcmp(activePin.sources(:,2),digest)));
            testCase.assertEqual(which('mstan.cmdstan_pin'),compiler);
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.assertTrue(active,detail);
        end

        function addBundle(fixture)
            addpath(fixture.StanBundle,fixture.MpmBundle,'-begin');
        end

        function root = makeRoot(fixture,root,kind)
            assert(startsWith(root,[fixture.Work filesep]),'Fixture path is outside the sandbox.');
            pin = mstan.cmdstan_release_pin();
            localWrite(fullfile(root,'runCmdStanTests.py'),'fixture path marker');
            sources = [pin.sources(:,1); {pin.stanc}];
            for k = 1:numel(sources)
                localWrite(fullfile(root,sources{k}),'pinned fixture bytes');
            end
            compiler = fullfile(root,pin.stanc);
            if strcmp(kind,'spoof')
                localWrite(compiler,sprintf('#!/bin/sh\necho stanc3 v2.40.0\n'));
            end
            if ~ispc
                assert(java.io.File(compiler).setExecutable(true,true));
            end
            if any(strcmp(kind,{'compiler','spoof'}))
                return;
            end
            assert(any(strcmp(kind,{'ready','migration'})));
            additional = {'stan/lib/stan_math/make/dependencies';'src/cmdstan/command.hpp'; ...
                'src/cmdstan/main.cpp';'src/cmdstan/stansummary.cpp'; ...
                'src/cmdstan/stansummary_helper.hpp';'make/command'; ...
                'stan/src/stan/model/model_header.hpp'; ...
                'stan/lib/stan_math/make/compiler_flags'; ...
                'stan/lib/stan_math/make/libraries'};
            for k = 1:numel(additional)
                localWrite(fullfile(root,strrep(additional{k},'/',filesep)),'pinned fixture bytes');
            end
            products = {'src/cmdstan/main.o';'src/cmdstan/main.d'; ...
                'bin/cmdstan/stansummary.o';'bin/cmdstan/print.o';'bin/cmdstan/diagnose.o'; ...
                'stan/lib/stan_math/lib/sundials_6.1.1/lib/libsundials_nvecserial.a'; ...
                'stan/lib/stan_math/lib/sundials_6.1.1/lib/libsundials_cvodes.a'; ...
                'stan/lib/stan_math/lib/sundials_6.1.1/lib/libsundials_idas.a'; ...
                'stan/lib/stan_math/lib/sundials_6.1.1/lib/libsundials_kinsol.a'};
            tools = {'bin/stansummary';'bin/print';'bin/diagnose'};
            tbb = 'stan/lib/stan_math/lib/tbb/';
            if ispc
                tools = strcat(tools,'.exe');
                runtime = {[tbb 'tbb.dll'];'bin/tbb.dll'};
            elseif ismac
                runtime = strcat(tbb,{'libtbb.dylib';'libtbbmalloc.dylib';'libtbbmalloc_proxy.dylib'});
            else
                runtime = {[tbb 'libtbb.so.2']};
            end
            products = strrep([products; tools; runtime],'/',filesep);
            records = struct('path',products,'sha256',cell(size(products)));
            for k = 1:numel(products)
                file = fullfile(root,products{k});
                localWrite(file,'fixture runtime');
                records(k).sha256 = psyrat_hash_file(file);
                assert(java.io.File(file).setLastModified(int64(1900000000000)));
            end
            if ~ispc
                for k = 1:numel(tools)
                    assert(java.io.File(fullfile(root,strrep(tools{k},'/',filesep))).setExecutable(true,true));
                end
            end
            if strcmp(kind,'ready')
                mkdir(fullfile(root,'.psyrat-managed-install'));
                receipt = struct('schema',1,'version',pin.version,'root',root, ...
                    'archive_sha256',pin.archive_sha256,'files',records);
                localWrite(fullfile(root,'.psyrat-install-receipt.json'),jsonencode(receipt));
            end
        end

        function write(~,filename,body)
            localWrite(filename,body);
        end
    end

    methods (Access = private)
        function installDoubles(fixture)
            folder = fullfile(fixture.Project,'subroutines','installation');
            code = sprintf([ ...
                'function [ok,output] = psyrat_discovery_fixture_probe(root,program,arg)\n' ...
                'assert(startsWith(root,''%s'') && startsWith(program,[root filesep]));\n' ...
                'assert(isfile(program));\n' ...
                '[~,name] = fileparts(program);\n' ...
                'if strcmp(arg,''--version'') && strcmp(name,''stanc'')\n' ...
                '    output = ''stanc3 v2.40.0'';\n' ...
                'elseif strcmp(arg,''--help'') && strcmp(name,''stansummary'')\n' ...
                '    output = ''Allowed options --autocorr --csv_filename --include_param --percentiles --sig_figs Sampler csv files'';\n' ...
                'else\n    error(''Fixture:unexpectedProbe'',''Unexpected program or arguments'');\nend\n' ...
                'fid = fopen(''%s'',''a''); assert(fid > 0);\n' ...
                'fprintf(fid,''%%s %%s\\n'',name,arg); fclose(fid);\n' ...
                'ok = true;\nend\n'],localQuote([fixture.Work filesep]),localQuote(fixture.ProbeLog));
            localWrite(fullfile(folder,'psyrat_discovery_fixture_probe.m'),code);
            events = {
                'psyrat_start','varargin','', '';
                'questdlg','varargin','value', ['assert(strcmp(varargin{end},''Cancel'')); ' ...
                    'value = getenv(''PSYRAT_FIXTURE_DIALOG'');'];
                'uigetdir','varargin','value','value = 0;';
                'uiputfile','varargin','[name,folder]','name = 0; folder = 0;';
                'errordlg','varargin','','assert(strcmp(varargin{end},''modal''));'};
            for k = 1:size(events,1)
                name = events{k,1};
                signature = name;
                if ~isempty(events{k,3})
                    signature = [events{k,3} ' = ' name];
                end
                code = sprintf(['function %s(%s)\n' ...
                    'fid = fopen(''%s'',''a''); assert(fid > 0);\n' ...
                    'fprintf(fid,''%s\\n''); fclose(fid);\n%s\nend\n'], ...
                    signature,events{k,2},localQuote(fixture.EventLog),name,events{k,4});
                localWrite(fullfile(folder,[name '.m']),code);
            end
            installer = fullfile(folder,'psyrat_installdependents.m');
            source = fileread(installer);
            source = localReplace(source,'    local_require_toolchain();', ...
                '    error(''Fixture:unexpectedToolchain'',''Test entered toolchain setup.'');');
            source = localReplace(source,'psyrat_guistatus(depcheck);', ...
                'error(''Fixture:unexpectedInstall'',''Test entered installation.'');');
            localWrite(installer,source);
        end
    end
end

function localCopy(project,copy,relative)
destination = fullfile(copy,relative);
parent = fileparts(destination);
if ~isfolder(parent)
    mkdir(parent);
end
[ok,message] = copyfile(fullfile(project,relative),destination);
assert(ok,message);
end

function text = localReplace(text,old,replacement)
assert(isscalar(strfind(text,old)),'The fixture boundary changed: %s',old);
text = strrep(text,old,replacement);
end

function localWrite(filename,body)
folder = fileparts(filename);
if ~isfolder(folder)
    mkdir(folder);
end
fid = fopen(filename,'w');
assert(fid > 0,'Could not write sandbox fixture %s.',filename);
clean = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',body);
end

function escaped = localQuote(value)
escaped = strrep(value,'''','''''');
end

function localRestore(names,saved,savedPath,savedFolder,savedHome)
cd(savedFolder);
path(savedPath);
for k = 1:numel(names)
    setenv(names{k},saved{k});
end
java.lang.System.setProperty('user.home',savedHome);
rehash;
end
