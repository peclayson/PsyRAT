function M = psyrat_cmdstan_make_settings(home,model)
%PSYRAT_CMDSTAN_MAKE_SETTINGS The C++ build settings of a CmdStan home, as make evaluates them.
%   M = PSYRAT_CMDSTAN_MAKE_SETTINGS(HOME) asks make, in the CmdStan home
%   HOME, for the values of CXX, CXX_VERSION, CXXFLAGS, CPPFLAGS, LDFLAGS,
%   LDLIBS, STAN_THREADS, STAN_NO_RANGE_CHECKS, STAN_CPP_OPTIMS and O, and
%   returns the hash of what make prints. The command is run as
%       make -o src/cmdstan/main.d PSYRAT_Q_CXX='...' ... print-PSYRAT_Q_CXX ...
%   with one command-line definition and one print target per variable
%   (BOUNDARIES, below, says why the values are printed through these
%   definitions and not through print-CXX and so on directly).
%   GNU make's -o FILE (--old-file): "Do not remake the file file even if it
%   is older than its dependencies ... its rules are ignored". CmdStan's
%   makefile includes src/cmdstan/main.d for any goal other than clean
%   (makefile:258-262 in CmdStan 2.38.0) and has a rule that regenerates
%   such .d files with the compiler (stan_math make/dependencies:12-15); -o
%   makes sure make regenerates nothing and writes nothing into the home.
%   If main.d is missing, make cannot include it and stops: unavailable.
%
%   M = PSYRAT_CMDSTAN_MAKE_SETTINGS(HOME,MODEL) also checks that the model
%   binary that ran was COMPILED IN THIS RUN (unit 9b, round 2), so that the
%   settings make reports now are the settings it was compiled with. MODEL
%   has the fields binary (fit.model.model_binary_path) and program
%   (fit.model.model_path, the .stan file StanModel writes when it is
%   constructed, before it compiles). The binary must exist and must not be
%   older than the program (file modification times): psyrat_computevarcomp
%   gives every fit a model name of its own within a session
%   (psyrat_modelname: a timestamp to the second and a six-digit number
%   drawn from MATLAB's global random stream), and StanModel compiles whenever
%   no binary of that name exists (StanModel.is_compiled,
%   ensure_model_compiled), so a binary older than this run's program would
%   be one left from another run under the same name. Then the result is
%   unavailable ('model_binary_predates_program'). M.binary_sha256 records
%   the binary's SHA-256 (informational: it differs across machines and
%   folders and does not enter the label digest). It is the compiler identity of
%   the fit certificate (unit 9b; external review u09, finding 3; the
%   condition C4 of the unit-9 report): psyrat_gamma_difftrt_capture records
%   M.sha256 for each fitted stratum as cmdstan_build.make_settings_sha256,
%   and psyrat_gamma_difftrt_certificate requires it in the build identity.
%
%   WHY MAKE. CmdStan compiles a model with make in the CmdStan home, and
%   make decides the compiler (CXX), its version (CXX_VERSION, which CmdStan's
%   stan/lib/stan_math/make/compiler_flags sets from '$(CXX)
%   -dumpfullversion -dumpversion') and the flags (CXXFLAGS, CPPFLAGS, ...)
%   from make/local, the makefiles AND the process environment. Asking make
%   to print its own variables (CmdStan's rule 'print-%  : ; @echo $* =
%   $($*)', makefile:337 in CmdStan 2.38.0) gives the settings exactly as
%   make evaluates them, also those set in the environment rather than in
%   make/local, which hashing make/local cannot see.
%
%   HOW IT IS RUN. As the bundled MatlabStan runs make to compile a model
%   (StanModel.compile, bundled_dependents/MatlabStan-2.15.1.0/
%   StanModel.m:966-972): processManager with 'workingDir' the home, standard
%   output kept (MatlabProcessManager's p.stdout, a cellstr of lines;
%   p.exitValue). It inherits MATLAB's environment, as the compilation did.
%   One difference: the command is a CELL ARRAY, one element per argument.
%   processManager (set.command) turns a cell into a java.lang.String array
%   and Runtime.exec passes each element to make as one argument, with no
%   shell and no splitting at spaces, so each definition below reaches make
%   whole (a single string would be split at its spaces by Runtime.exec). The wait is BOUNDED (TimeoutSeconds,
%   30 s); a call that does not end in time is stopped, and the result is
%   unavailable. If MATLAB's pause is switched off (pause('off')), the
%   output timer cannot run and the result is unavailable (fails closed).
%   Never throws; never changes anything. COST: one make call per fitted
%   stratum, ESTIMATED 0.2 to 1 s (make parses CmdStan's makefiles and runs
%   '$(CXX) -dumpfullversion' once); not measured.
%
%   BOUNDARIES (second review of 999267d, finding 6). CmdStan's rule
%   'print-%  : ; @echo $* = $($*)' hands a variable's value to the shell
%   UNQUOTED, and the shell removes quotes, splits words and expands $ and
%   globs before echo joins the words with single spaces. A CXXFLAGS of
%   -DA="x -DB=1" (one compiler argument) and one of -DA=x -DB=1 (two
%   arguments, the second defining B) then print the same line, although
%   the compilation, whose shell splits the same text, received different
%   arguments. So each NAME is printed through a variable defined on make's
%   command line,
%       PSYRAT_Q_NAME='$(subst ','\'',$(subst \,\\,$(NAME)))'
%   whose value is NAME's value as make holds it (expanded when printed, so
%   after every makefile and the environment are read) with every backslash
%   doubled and every single quote written '\'', wrapped in single quotes.
%   CmdStan's print rule then hands the shell one single-quoted word, which
%   reaches echo unchanged apart from the doubled backslashes. Whether echo
%   reads backslash escapes differs between shells; every backslash echo
%   sees is one of a doubled pair, so an echo that reads escapes prints each
%   pair as one backslash and one that does not prints the pair. The digest
%   does not depend on which: for a given shell two different values always
%   print differently (a value printed by one shell may differ from the same
%   value printed by another, which fails closed: another digest). GNU
%   make 3.81 (macOS) has no --eval; command-line definitions and $(subst)
%   it has. The definitions only add new variables (PSYRAT_Q_*), so the
%   values of the ten variables are not changed by them.
%
%   WHAT IS HASHED (schema 3). The line 'psyrat_cmdstan_make_settings
%   schema=3', then the ten lines 'PSYRAT_Q_NAME = value' exactly as make
%   printed them (only the line terminator removed, so an empty value keeps
%   the space after '='; schema 2 trimmed each line, which lost a trailing
%   space of the value: second review of 0ca2128, finding 1), in the order
%   above, each required exactly once, with every occurrence of the home's
%   path (as given and as its canonical path, which make's $(CURDIR) may
%   report; also with forward slashes, and with doubled backslashes, the
%   form a backslash may take in the printed value) replaced by '<home>', so
%   that the same CmdStan in another folder hashes the same and no user
%   folder is stored. The schema line makes every digest of this definition
%   differ from one made under the earlier, shell-echoed lines. M.text is
%   that normalized text; M.sha256 its SHA-256 (psyrat_canonical_digest of
%   the char text).
%
%   LIMITS, FOR THE FREEZE RECORD.
%     - The digest is of the TEXT make holds for each variable, before any
%       shell runs (BOUNDARIES above), not of the arguments the compiler
%       received. Whitespace inside a value is therefore significant, and
%       so are leading and trailing spaces of a value, which are part of
%       the digest (only the line terminator of the printed line is
%       removed; second review of 0ca2128, finding 1): two
%       builds that give the compiler the same arguments (for example
%       '-O3  -g' and '-O3 -g') can hash differently, which fails closed (a
%       validated digest is not matched). Expansions the compile shell
%       performs ($$VAR, globs, backquotes) are hashed as the text that asks
%       for them, not as what they became at compile time (independent
%       review of the fix, m6).
%     - A value that spans several lines (possible only through make's
%       define) is not one shell word; make then fails and the result is
%       unavailable ('make_failed:<exit value>'; not tested).
%     - Apple clang's -dumpfullversion reports major.minor.patch only, so two
%       Apple clang builds with the same version number are not told apart.
%     - The settings are read when the stratum is captured, after the fit.
%       An environment change made inside MATLAB (setenv) between the
%       compilation and the capture is not seen; psyrat_computevarcomp itself
%       sets STAN_THREADS and STAN_NUM_THREADS around a threaded run, which a
%       validated label precludes anyway (label_precluded_by: threading).
%     - Compiler flags given on the make command line of the compilation
%       (StanModel.ensure_model_compiled passes 'STAN_THREADS=true' for a
%       threaded model) are not on this command line.
%     - CmdStan's own objects that the model binary LINKS were compiled when
%       CmdStan was built (src/cmdstan/main.o, the precompiled model header,
%       libstan, TBB, the Sundials libraries), possibly under other settings
%       than make reports now; they are not identified (only bin/stanc and
%       make/local are hashed, by the capture).
%     - Two runs that get the SAME model name share the program, binary and
%       data files in the CmdStan output folder, and the time check cannot
%       tell them apart. The six digits of psyrat_modelname come from MATLAB's
%       global random stream (randi), which starts in the same state in every
%       fresh MATLAB session, so two sessions (for example two batch jobs)
%       that fit in the same second with a shared CmdStan output folder get
%       the same name. This predates unit 9b and concerns every design;
%       recorded for the maintainer, not handled here.
%     - The output-loss race of processManager is handled by a final read; if
%       lines are still missing, the result is 'make_output_incomplete'
%       (fails closed). Expected: rarely, if ever, after the final read.
%
%   OUTPUT, scalar struct M: status ('complete' or 'unavailable'), sha256
%   ('' when unavailable), text ('' when unavailable), names (the variables),
%   binary_sha256 (the model binary's SHA-256 when MODEL is given),
%   reasons (cellstr: 'model_binary_unavailable', 'model_program_unavailable',
%   'model_binary_predates_program', 'model_binary_unreadable',
%   'home_unavailable', 'process_manager_unavailable',
%   'make_timeout', 'make_failed:<exit value>', 'make_output_incomplete:
%   <name>', 'make_settings_error:<identifier>').
%
%   No random number is drawn, nothing is kept between calls, and no file
%   is written.
%
%   See also PSYRAT_GAMMA_DIFFTRT_CAPTURE, PSYRAT_GAMMA_DIFFTRT_CERTIFICATE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

names = {'CXX','CXX_VERSION','CXXFLAGS','CPPFLAGS','LDFLAGS','LDLIBS', ...
    'STAN_THREADS','STAN_NO_RANGE_CHECKS','STAN_CPP_OPTIMS','O'};
TimeoutSeconds = 30;
M = struct('status','unavailable','sha256','','text','','names',{names}, ...
    'binary_sha256','','reasons',{cell(1,0)});
try
    if nargin >= 2 && ~isempty(model)
        [M.binary_sha256,why] = local_binary_of_this_run(model);
        if ~isempty(why)
            M.reasons = {why};
            return
        end
    end
    if ~(ischar(home) && ~isempty(home) && exist(home,'dir') == 7)
        M.reasons = {'home_unavailable'};
        return
    end
    if exist('processManager','class') ~= 8 && exist('processManager','file') ~= 2
        M.reasons = {'process_manager_unavailable'};
        return
    end
    %BOUNDARIES (header): one command-line definition per NAME, which
    %evaluates to
    %    PSYRAT_Q_NAME='$(subst ','\'',$(subst \,\\,$(NAME)))'
    %(in the MATLAB literal below every single quote is written twice), and
    %one print target per definition. A cell array, so that each definition
    %reaches make as one argument (header, HOW IT IS RUN).
    defs = cell(1,numel(names));
    for k = 1:numel(names)
        defs{k} = ['PSYRAT_Q_' names{k} '=''$(subst '',''\'''',$(subst \,\\,$(' ...
            names{k} ')))'''];
    end
    command = [{'make','-o','src/cmdstan/main.d'} defs strcat('print-PSYRAT_Q_',names)];
    p = processManager('id','make settings','command',mstan.cmdstan_child_command(command), ...
        'workingDir',home,'keepStdout',true,'keepStderr',true, ...
        'printStdout',false,'printStderr',false,'pollInterval',0.005);
    %processManager drains the output streams with a MATLAB timer, which
    %runs only while MATLAB processes events: pause, not a Java sleep, so
    %the timer reads the lines as make writes them, and once more after it
    %exits (its last poll stops the timer).
    started = tic;
    while p.running && toc(started) < TimeoutSeconds
        pause(0.05);
    end
    if p.running
        p.stop();
        M.reasons = {'make_timeout'};
        return
    end
    pause(0.2);
    ev = p.exitValue;
    out = p.stdout;
    %processManager's timer reads the streams and only then asks whether the
    %process still runs (processManager.m:509-544); lines written in between
    %stay unread when the timer stops. One final read after the process has
    %ended collects them (the reader is a hidden, publicly readable property).
    try
        if iscell(out)
            out = [reshape(out,[],1); ...
                reshape(processManager.readStream(p.stdoutReader),[],1)];
        end
    catch
        %nothing more to read; an incomplete output fails closed below
    end
    p.stop();
    if ~isequal(ev,0)
        M.reasons = {sprintf('make_failed:%g',ev)};
        return
    end
    if ischar(out)
        out = {out};
    end
    if ~iscell(out)
        out = {};
    end
    lines = cell(1,numel(names));
    for k = 1:numel(names)
        %the line of the boundary-preserving variable (BOUNDARIES, header)
        hit = out(startsWith(out,['PSYRAT_Q_' names{k} ' =']));
        if numel(hit) ~= 1
            M.reasons{end+1} = ['make_output_incomplete:' names{k}];
            continue
        end
        %Only the line terminator is removed (second review of 0ca2128,
        %finding 1): a trailing space can be part of the value (after a
        %final backslash it decides whether the shell joins two words), so
        %the value is kept exactly as make printed it.
        lines{k} = regexprep(hit{1},'[\r\n]+$','');
    end
    if ~isempty(M.reasons)
        return
    end
    %schema 3 (header, WHAT IS HASHED): the first line names the definition,
    %so a digest of this text never equals one made from the earlier
    %definitions (the shell-echoed lines; schema 2's trimmed lines)
    text = ['psyrat_cmdstan_make_settings schema=3' newline sprintf('%s\n',lines{:})];
    %the home's path, as given and as its canonical path, becomes <home>
    spellings = {home};
    try
        f = java.io.File(home);
        spellings{end+1} = char(f.getCanonicalPath());
    catch
        %the path as given is enough
    end
    %also with forward slashes, and with every backslash doubled, the form a
    %backslash may take in the printed value (BOUNDARIES, header)
    spellings = [spellings strrep(spellings,'\','/') strrep(spellings,'\','\\')];
    spellings = unique(spellings);
    [~,order] = sort(cellfun(@numel,spellings),'descend');
    for k = order
        text = strrep(text,spellings{k},'<home>');
    end
    M.text = text;
    M.sha256 = psyrat_canonical_digest(text);
    M.status = 'complete';
catch err
    M.status = 'unavailable';
    M.sha256 = '';
    M.text = '';
    id = err.identifier;
    if isempty(id)
        id = 'no_identifier';
    end
    M.reasons = {['make_settings_error:' id]};
end
end

function [hex,why] = local_binary_of_this_run(model)
%The SHA-256 of the model binary, and '' or the reason it cannot be shown to
%have been compiled in this run (header).
hex = '';
why = '';
binary = '';
program = '';
if isstruct(model) && isscalar(model)
    if isfield(model,'binary') && ischar(model.binary)
        binary = model.binary;
    end
    if isfield(model,'program') && ischar(model.program)
        program = model.program;
    end
end
if isempty(binary) || exist(binary,'file') ~= 2
    why = 'model_binary_unavailable';
    return
end
if isempty(program) || exist(program,'file') ~= 2
    why = 'model_program_unavailable';
    return
end
db = dir(binary);
dp = dir(program);
if ~(isscalar(db) && isscalar(dp) && db.datenum >= dp.datenum)
    why = 'model_binary_predates_program';
    return
end
try
    hex = psyrat_hash_file(binary);
catch
    why = 'model_binary_unreadable';
end
end
