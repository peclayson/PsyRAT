classdef PsyRATGammaRefitHarness
    %PSYRATGAMMAREFITHARNESS Drive the real estimation wrapper with stub engines for Gamma 15/16.
    %
    % Used by tests/TestGammaDifftrtRefitPolicy.m. No CmdStan is run.
    %
    % HOW A RUN IS FAKED (the convention of tests/TestWarpNonConvergenceMessage.m).
    % One-line stub files named like the shadowed functions are written to a
    % temporary folder that is put FIRST on the path. Each stub forwards to a
    % static method of this class, and the methods keep their state in one
    % base-workspace variable, PSYRAT_TEST_G1516 (the convention the existing
    % wrapper tests use: the stubs are separate functions and have no other
    % shared place). The REAL psyrat_computevarcompwarp, psyrat_checkconv and
    % the new Gamma 15/16 functions run unchanged.
    %   engine      psyrat_computevarcomp: counts its calls, records the
    %               name/value arguments of each call, and returns the next
    %               result of a queue (the last one repeats). A queue entry
    %               that is text is an error identifier, raised as the
    %               bounded wait raises its errors inside the real engine.
    %               Like the real engine it stamps nwarmup, nsampling, niter,
    %               nchains and seed on the result (psyrat_computevarcomp,
    %               "REL.niter = niter" and the lines after it); a result with
    %               stub_stamp_args true also gets the sampler arguments the
    %               capture would record (sampler_diag{s}.args), with the
    %               engine's 15/16 defaults (target 0.95, tree depth 12,
    %               radius 0.1) unless the call overrides them, and the
    %               fitted priors (the engine's overlay of the passed priors
    %               on psyrat_default_priors).
    %   gate        psyrat_gamma_difftrt_gate (only when a test asks for the
    %               scripted gate): counts its calls, records what it was
    %               given, and returns the next scripted gate record, tagged
    %               with its call number and the result's test token, so a
    %               test can show which call produced a stored record.
    %   reruncheck  psyrat_reruncheck (interactive tests): counts the
    %               dialogs, prints a marker line so the console shows where
    %               each dialog came, and leaves a hidden figure tagged
    %               psyrat_gui holding the scripted answer, as the real dialog
    %               does; the answer 'gone' leaves no figure (a dialog that
    %               disappeared, council G13).
    %   identity    the four Gamma 15/16 functions as identities, which turns
    %               the wrapper back into its pre-change form (see
    %               TestGammaDifftrtRefitPolicy, other designs).

    methods (Static)

        % =================================================================
        % Stubs
        % =================================================================

        function reset(rels,gates,answers)
            %RESET Start a fresh run state with the given queues.
            if nargin < 2
                gates = {};
            end
            if nargin < 3
                answers = {};
            end
            S = struct('calls',0,'args',{{}},'rels',{rels},'gates',{gates}, ...
                'gate_calls',0,'gate_seen',{{}},'answers',{answers},'asks',0);
            assignin('base','PSYRAT_TEST_G1516',S);
        end

        function S = state()
            S = evalin('base','PSYRAT_TEST_G1516');
        end

        function REL = engine(varargin)
            %The stub engine (see the class header).
            S = PsyRATGammaRefitHarness.state();
            S.calls = S.calls + 1;
            args = struct();
            for k = 1:2:numel(varargin)
                if ischar(varargin{k})
                    args.(varargin{k}) = varargin{k+1};
                end
            end
            S.args{end+1} = args;
            assignin('base','PSYRAT_TEST_G1516',S);
            R = S.rels{min(S.calls,numel(S.rels))};
            if ischar(R)
                error(R,'Stub engine raised %s.',R);
            end
            R.nwarmup = args.warmup;
            R.nsampling = args.sampling;
            R.niter = args.warmup + args.sampling;
            R.nchains = args.chains;
            R.seed = args.seed;
            if isfield(R,'stub_stamp_args')
                if R.stub_stamp_args
                    R = PsyRATGammaRefitHarness.stampArgs(R,args);
                end
                R = rmfield(R,'stub_stamp_args');
            end
            REL = R;
        end

        function R = stampArgs(R,args)
            %The sampler arguments psyrat_gamma_difftrt_capture records, as
            %the real engine would set them for a Gamma 15/16 fit.
            ad = 0.95;
            if isfield(args,'adapt_delta') && ~isempty(args.adapt_delta)
                ad = args.adapt_delta;
            end
            md = 12;
            if isfield(args,'max_treedepth') && ~isempty(args.max_treedepth)
                md = args.max_treedepth;
            end
            threads = 1;
            if isfield(args,'withinchain') && ~isempty(args.withinchain) && args.withinchain > 1
                threads = args.withinchain;
            end
            for s = 1:numel(R.out.sampler_diag)
                a = R.out.sampler_diag{s}.args;
                a.adapt_delta = ad;
                a.max_treedepth = md;
                a.num_warmup = args.warmup;
                a.num_samples = args.sampling;
                a.seed = args.seed;
                a.nchains = args.chains;
                a.threads_per_chain_requested = threads;
                R.out.sampler_diag{s}.args = a;
            end
            pr = psyrat_default_priors();
            if isfield(args,'priors') && isstruct(args.priors)
                pr = PsyRATGammaRefitHarness.mergePriors(pr,args.priors);
            end
            R.priors = pr;
        end

        function p = mergePriors(defaults,user)
            %The engine's overlay (psyrat_computevarcomp, psyrat_merge_priors).
            p = defaults;
            fams = fieldnames(user);
            for i = 1:numel(fams)
                fam = fams{i};
                if isfield(p,fam) && isstruct(p.(fam)) && isstruct(user.(fam))
                    keys = fieldnames(user.(fam));
                    for j = 1:numel(keys)
                        p.(fam).(keys{j}) = user.(fam).(keys{j});
                    end
                else
                    p.(fam) = user.(fam);
                end
            end
        end

        function [G,timing] = gate(REL,sel)
            %The scripted gate (see the class header).
            S = PsyRATGammaRefitHarness.state();
            S.gate_calls = S.gate_calls + 1;
            token = NaN;
            if isfield(REL,'test_token')
                token = REL.test_token;
            end
            S.gate_seen{end+1} = struct('analysis',REL.analysis,'token',token, ...
                'sel_empty',isempty(sel));
            assignin('base','PSYRAT_TEST_G1516',S);
            G = S.gates{min(S.gate_calls,numel(S.gates))};
            G.test_call = S.gate_calls;
            G.test_token = token;
            timing = struct('seconds',struct('total',0.5),'cost',struct());
        end

        function reruncheck()
            %The scripted dialog (see the class header).
            S = PsyRATGammaRefitHarness.state();
            S.asks = S.asks + 1;
            assignin('base','PSYRAT_TEST_G1516',S);
            fprintf('[[test: rerun dialog %d]]\n',S.asks);
            a = S.answers{min(S.asks,numel(S.answers))};
            if ischar(a) && strcmp(a,'gone')
                return
            end
            %A close request leaves the figure alive, as the real dialog's
            %handler does (psyrat_reruncheck, psyrat_rerunclose), so that the
            %caller's close-then-delete sequence works as in production.
            h = figure('Visible','off','Tag','psyrat_gui','CloseRequestFcn','');
            guidata(h,a);
        end

        function folder = installStubs(testCase,names)
            %Write the named stubs to a new folder first on the path for the
            %rest of the test. NAMES is a subset of {'engine','gate',
            %'reruncheck','identity'}.
            folder = tempname;
            mkdir(folder);
            files = PsyRATGammaRefitHarness.stubFiles(names);
            for k = 1:size(files,1)
                PsyRATGammaRefitHarness.writeText(fullfile(folder,files{k,1}),files{k,2});
            end
            testCase.addTeardown(@() PsyRATGammaRefitHarness.removeDir(folder));
            testCase.addTeardown(@() rmpath(folder));
            testCase.addTeardown(@() PsyRATGammaRefitHarness.clearStubbed());
            testCase.addTeardown(@() evalin('base','clear PSYRAT_TEST_G1516'));
            addpath(folder,'-begin');
            PsyRATGammaRefitHarness.clearStubbed();
        end

        function files = stubFiles(names)
            files = cell(0,2);
            if ismember('engine',names)
                files(end+1,:) = {'psyrat_computevarcomp.m', sprintf([ ...
                    'function REL = psyrat_computevarcomp(varargin)\n' ...
                    'REL = PsyRATGammaRefitHarness.engine(varargin{:});\n' ...
                    'end\n'])};
            end
            if ismember('gate',names)
                files(end+1,:) = {'psyrat_gamma_difftrt_gate.m', sprintf([ ...
                    'function [G,timing] = psyrat_gamma_difftrt_gate(REL,sel)\n' ...
                    '[G,timing] = PsyRATGammaRefitHarness.gate(REL,sel);\n' ...
                    'end\n'])};
            end
            if ismember('reruncheck',names)
                files(end+1,:) = {'psyrat_reruncheck.m', sprintf([ ...
                    'function psyrat_reruncheck\n' ...
                    'PsyRATGammaRefitHarness.reruncheck();\n' ...
                    'end\n'])};
            end
            if ismember('identity',names)
                files(end+1,:) = {'psyrat_gamma_difftrt_prefit.m', sprintf([ ...
                    'function [p,g] = psyrat_gamma_difftrt_prefit(p,varargin)\n' ...
                    'g = [];\n' ...
                    'end\n'])};
                files(end+1,:) = {'psyrat_gamma_difftrt_postfit.m', sprintf([ ...
                    'function [R,g,r] = psyrat_gamma_difftrt_postfit(R,g,varargin)\n' ...
                    'r = [];\n' ...
                    'end\n'])};
                files(end+1,:) = {'psyrat_gamma_difftrt_finalize.m', sprintf([ ...
                    'function R = psyrat_gamma_difftrt_finalize(R,varargin)\n' ...
                    'end\n'])};
            end
        end

        function clearStubbed()
            clear psyrat_computevarcomp psyrat_gamma_difftrt_gate psyrat_reruncheck
            clear psyrat_gamma_difftrt_prefit psyrat_gamma_difftrt_postfit
            clear psyrat_gamma_difftrt_finalize
        end

        % =================================================================
        % Results and gate records
        % =================================================================

        function R = rel(analysis,varargin)
            %A minimal synthetic result the real psyrat_checkconv, postfit
            %and finalize read. ANALYSIS is 15, 16 or an analysis name.
            %Options: 'Family' ('gamma'), 'Early' (true: the early check
            %passes; false: it fails through a MEASURED R-hat and effective
            %sample size; 'unavailable': it fails through a row whose R-hat
            %is NaN, a diagnostic that more iterations cannot supply),
            %'Token' (NaN), 'Strata' (1), 'StampArgs' (true for a Gamma
            %result).
            p = inputParser;
            p.addParameter('Family','gamma');
            p.addParameter('Early',true);
            p.addParameter('Token',NaN);
            p.addParameter('Strata',1);
            p.addParameter('StampArgs',[]);
            p.parse(varargin{:});
            o = p.Results;
            if isnumeric(analysis)
                name = PsyRATGammaRefitHarness.analysisName(analysis);
            else
                name = analysis;
            end
            R = struct();
            R.analysis = name;
            if ~isempty(o.Family)
                R.family = o.Family;
            end
            R.gammascale = 2;
            R.nchains = 4;
            R.out = struct();
            R.out.labels = arrayfun(@(s) sprintf('G%d',s),1:o.Strata,'UniformOutput',false);
            if ischar(o.Early) && strcmp(o.Early,'unavailable')
                %A sampled coordinate the gate does not gate, with a finite
                %effective sample size and an R-hat that is not a number.
                row = {'u_po[1,1]', 4000, NaN};
            elseif o.Early
                row = {'lp__', 4000, 1.0};
            else
                row = {'sig_id', 23.5, 1.37};
            end
            R.out.conv = struct();
            R.out.conv.data = repmat({[{'name','n_eff','r_hat'}; row]},1,o.Strata);
            args = struct('adapt_delta',[],'max_treedepth',[],'num_warmup',[], ...
                'num_samples',[],'thin',1,'seed',[],'init',0.1,'nchains',[], ...
                'num_threads',[],'threads_per_chain_requested',[],'metric','diag_e');
            R.out.sampler_diag = repmat({struct('args',args, ...
                'args_echo',struct('checked',true(1,4),'mismatches',{{}}))},1,o.Strata);
            R.test_token = o.Token;
            stamp = o.StampArgs;
            if isempty(stamp)
                stamp = strcmp(o.Family,'gamma');
            end
            R.stub_stamp_args = stamp;
        end

        function R = fixtureRel(varargin)
            %A production-format result from PsyRATGammaGateFixture (real
            %draw index, sampler arrays, joint log likelihoods), with the
            %fields the wrapper's early check needs. Arguments go to
            %PsyRATGammaGateFixture.build.
            R = PsyRATGammaGateFixture.build(varargin{:});
            R.nchains = PsyRATGammaGateFixture.Chains;
            R.priors = psyrat_default_priors();
            R.test_token = NaN;
        end

        function name = analysisName(analysis)
            if analysis == 15
                name = 'ic_diff_dynrel_trt';
            else
                name = 'ic_diff_dynrel_sserrvar_trt';
            end
        end

        function G = scriptedGate(category,analysis,codes,reasons)
            %A gate record with the fields postfit and finalize read.
            %CATEGORY: 'passed', 'failed_allowed', 'failed_never',
            %'failed_frozen' or 'unevaluable'. The driving analysis carries
            %the category; for an analysis-16 result the gate of analysis 15
            %carries it too. The default code of 'failed_allowed' is a
            %standard-error failure: since policy version 4 a tail-k
            %crossing is not a failure of the gate (owner ruling 1 of
            %2026-11-20), so 'khat_high' is no longer a code a refit can
            %rest on. 'failed_frozen' is a frozen stretch of a chain (owner
            %ruling 2 of 2026-11-20): evaluable, failed, never refitted.
            if nargin < 3 || isempty(codes)
                switch category
                    case 'passed'
                        codes = {};
                    case 'failed_allowed'
                        codes = {'mcse_rel_mean_high'};
                    case 'failed_never'
                        codes = {'divergent_transitions'};
                    case 'failed_frozen'
                        codes = {'frozen_chain'};
                    otherwise
                        codes = {'sampler_diag_unavailable'};
                end
            end
            if nargin < 4 || isempty(reasons)
                reasons = codes;
                if strcmp(category,'unevaluable') && isequal(codes,{'sampler_diag_unavailable'})
                    reasons = {'sampler_diag_unavailable:missing_column:energy__'};
                end
            end
            A = struct('applicable',true,'passed',false,'status','failed', ...
                'evaluable',true,'refit_allowed',false,'reasons',{reasons}, ...
                'codes',{codes},'failing_strata',1,'failing_labels',{{'G1'}}, ...
                'worst',struct(),'tail_only',struct(),'counts',struct(), ...
                'efficiency_notice',struct(), ...
                'mean_not_certified',struct('count',0,'quantities',{{}}, ...
                'khat',zeros(1,0),'reasons',{{}},'n_khat_high',0,'n_khat_unavailable',0, ...
                'count_at_kind',[0 0 0],'n_participant_rows',0), ...
                'whatif_not_a_criterion',struct('question','descriptive only', ...
                'count',0,'quantities',{{}},'khat',zeros(1,0),'reasons',{{}}, ...
                'would_pass',false,'verdict_would_differ',false));
            switch category
                case 'passed'
                    A.passed = true;
                    A.status = 'passed';
                    A.failing_strata = zeros(1,0);
                    A.failing_labels = {};
                case 'failed_allowed'
                    A.refit_allowed = true;
                case {'failed_never','failed_frozen'}
                    A.refit_allowed = false;
                case 'unevaluable'
                    A.evaluable = false;
            end
            N = A;
            N.applicable = false;
            N.passed = false;
            N.status = 'not_applicable';
            N.evaluable = false;
            N.refit_allowed = false;
            N.reasons = {};
            N.codes = {};
            P = psyrat_gamma_difftrt_policy();
            G = struct('schema',1,'policy_version',P.version, ...
                'policy_source','test_scripted_gate', ...
                'analysis',PsyRATGammaRefitHarness.analysisName(analysis), ...
                'selection',struct('CI',0.95,'obs',[],'nocc',[],'reltype',[1 2 3]), ...
                'analysis15',A,'analysis16',N,'cost',struct('seam_calls',1));
            if analysis == 16
                G.analysis16 = A;
            end
        end

        % =================================================================
        % Preferences, data and runs
        % =================================================================

        function [prefs,data] = gammaRun(analysis,savepath,varargin)
            %Preferences and data that resolve to Gamma analysis 15 or 16
            %(or a neighbor through the options), as the GUI would hand them
            %to the wrapper. Options: 'Interactive' (false), 'Batch' (true),
            %'Family' ('gamma'), 'Table' (diffTrtTable()), 'Savename'.
            p = inputParser;
            p.addParameter('Interactive',false);
            p.addParameter('Batch',true);
            p.addParameter('Family','gamma');
            p.addParameter('Table',[]);
            p.addParameter('Savename','g1516.psyrat');
            p.parse(varargin{:});
            o = p.Results;
            prefs = psyrat_defaults();
            prefs.proc.family = o.Family;
            prefs.proc.dynrel = 2;
            prefs.proc.diffest = 2;
            prefs.proc.ssubjrel = 1 + (analysis == 16);
            prefs.proc.sserrvar = prefs.proc.ssubjrel;
            prefs.proc.diffrescor = 1;
            prefs.proc.diffwpcov = 1;
            prefs.proc.splits = 1;
            prefs.proc.traceplots = 1;
            prefs.proc.nchains = 4;
            T = o.Table;
            if isempty(T)
                T = PsyRATGammaRefitHarness.diffTrtTable();
            end
            data = struct();
            data.proc = struct();
            data.proc.data = T;
            data.proc.savepath = savepath;
            data.proc.savename = o.Savename;
            data.proc.measheader = 'meas';
            data.proc.interactive = o.Interactive;
            if o.Batch
                data.proc.batchmode = true;
            end
        end

        function T = diffTrtTable(varargin)
            %Two events, two occasions, four trials, a constant moderator
            %per participant, and strictly positive scores (the Gamma
            %family's support). Options: 'NSub' (12), 'NDim' (1), 'Time'
            %(true), 'Group' (false).
            p = inputParser;
            p.addParameter('NSub',12);
            p.addParameter('NDim',1);
            p.addParameter('Time',true);
            p.addParameter('Group',false);
            p.parse(varargin{:});
            o = p.Results;
            events = {'gain','loss'};
            nocc = 1 + o.Time;
            n = o.NSub * 2 * nocc * 4;
            ids = cell(n,1); evs = cell(n,1); tm = cell(n,1); grp = cell(n,1);
            meas = zeros(n,1); dim1 = zeros(n,1); dim2 = zeros(n,1);
            r = 0;
            for s = 1:o.NSub
                sval = -1 + (s - 1) * (2 / (o.NSub - 1));
                for e = 1:2
                    for oc = 1:nocc
                        for t = 1:4
                            r = r + 1;
                            ids{r} = sprintf('s%02d',s);
                            evs{r} = events{e};
                            tm{r} = sprintf('t%d',oc);
                            grp{r} = char('A' + (s > o.NSub / 2));
                            meas(r) = 2 + 0.1 * t + 0.3 * oc + 0.5 * sval + (e == 1);
                            dim1(r) = sval;
                            dim2(r) = mod(s,3) - 1 + 0.05 * s;
                        end
                    end
                end
            end
            T = table(ids,meas,evs,dim1,'VariableNames',{'id','meas','event','dim1'});
            if o.Time
                T.time = tm;
            end
            if o.NDim == 2
                T.dim2 = dim2;
            end
            if o.Group
                T.group = grp;
            end
        end

        function T = oneFacetTable()
            %The one-facet table of TestWarpNonConvergenceMessage.
            ids = {}; meas = [];
            for s = 1:20
                for t = 1:8
                    ids{end+1,1} = sprintf('s%02d',s); %#ok<AGROW>
                    meas(end+1,1) = 5 + 0.1 * t + 0.05 * s; %#ok<AGROW>
                end
            end
            T = table(ids,meas,'VariableNames',{'id','meas'});
        end

        function out = runWarp(prefs,data)
            %Run the REAL wrapper and report what happened: the console
            %text, any error, the engine calls and their arguments, the
            %scripted-gate calls and dialogs, and what was saved.
            res = []; %#ok<NASGU>
            err = [];
            startdir = pwd;
            console = evalc(['try, res = psyrat_computevarcompwarp(''psyrat_prefs'',prefs,' ...
                '''psyrat_data'',data); catch caughtErr, err = caughtErr; end']);
            out = struct();
            out.console = console;
            out.err = err;
            out.pwd_restored = strcmp(pwd,startdir);
            S = PsyRATGammaRefitHarness.state();
            out.calls = S.calls;
            out.args = S.args;
            out.gate_calls = S.gate_calls;
            out.gate_seen = S.gate_seen;
            out.asks = S.asks;
            f = fullfile(data.proc.savepath,data.proc.savename);
            out.saved = isfile(f);
            [~,base] = fileparts(data.proc.savename);
            out.sidecar = fullfile(data.proc.savepath,[base '_runconfig.json']);
            out.has_sidecar = isfile(out.sidecar);
            out.rel = [];
            if out.saved
                L = load(f,'-mat');
                out.rel = L.psyrat_data.rel;
            end
        end

        function w = argList(out,name)
            %One argument of every engine call, as a row vector.
            w = cellfun(@(a) a.(name),out.args);
        end

        function n = countText(txt,pattern)
            n = numel(strfind(txt,pattern));
        end

        function clearOutputs(folder)
            %Delete everything in FOLDER, keeping the folder.
            d = dir(folder);
            for k = 1:numel(d)
                if any(strcmp(d(k).name,{'.','..'}))
                    continue
                end
                f = fullfile(folder,d(k).name);
                if d(k).isdir
                    rmdir(f,'s');
                else
                    delete(f);
                end
            end
        end

        % =================================================================
        % The engine's own resolution, without a fit
        % =================================================================

        function C = engineResolution(prefs,data)
            %Run the REAL wrapper and the REAL engine with the snapshot hook
            %PSYRAT_EMIT_MODEL_FILE (psyrat_run_stan writes the program and
            %raises PsyRAT:emitModelOnly before any CmdStan call; the hook
            %TestStanModelSnapshots uses), and report what the engine
            %resolved:
            %  C.outcome  'emitted' or 'error'
            %  C.id       the error identifier
            %  C.name     the analysis name of the case that emitted: the
            %             nearest assignment REL.analysis = '...' above the
            %             psyrat_run_stan call site the error stack names
            %  C.text     the emitted program
            %  C.gamma1516  true when the program is the Gamma 15/16 golden
            %             program and the case is 15 or 16
            %  C.analysis 15, 16 or NaN
            %  C.console  console text (the prefit notice appears here)
            %The Gamma 15 and 16 programs and Stan data are identical (the two
            %goldens are byte-identical), so the text says "Gamma 15 or 16"
            %and the call site tells the two apart.
            emitFile = [tempname '.stan'];
            old = getenv('PSYRAT_EMIT_MODEL_FILE');
            setenv('PSYRAT_EMIT_MODEL_FILE',emitFile);
            restore = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE',old));
            cleanup = onCleanup(@() PsyRATGammaRefitHarness.deleteIfExists(emitFile));
            err = [];
            console = evalc(['try, psyrat_computevarcompwarp(''psyrat_prefs'',prefs,' ...
                '''psyrat_data'',data); catch caughtErr, err = caughtErr; end']);
            C = struct('outcome','error','id','','name','','text','', ...
                'gamma1516',false,'analysis',NaN,'console',console);
            if isempty(err)
                C.id = 'no_error';
                return
            end
            C.id = err.identifier;
            if ~strcmp(err.identifier,'PsyRAT:emitModelOnly') || ~isfile(emitFile)
                return
            end
            C.outcome = 'emitted';
            C.text = fileread(emitFile);
            C.name = PsyRATGammaRefitHarness.caseName(err);
            golden = fileread(fullfile(PsyRATGammaRefitHarness.root(),'tests', ...
                'golden','stan','dynrel_gamma_ls_diff_trt_onefacet.stan'));
            names = {'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'};
            C.gamma1516 = strcmp(C.text,golden) && any(strcmp(C.name,names));
            if C.gamma1516
                C.analysis = 15 + strcmp(C.name,names{2});
            end
            clear restore cleanup
        end

        function name = caseName(err)
            %The analysis name of the engine case whose psyrat_run_stan call
            %raised ERR: the stack frame of psyrat_computevarcomp's main
            %function gives the line of the call, and the nearest line above
            %it of the form REL.analysis = '<name>'; names the case.
            name = '';
            k = find(arrayfun(@(f) strcmp(f.name,'psyrat_computevarcomp'),err.stack),1);
            if isempty(k)
                return
            end
            lines = splitlines(fileread(err.stack(k).file));
            for j = min(err.stack(k).line,numel(lines)):-1:1
                tok = regexp(lines{j},'^\s*REL\.analysis\s*=\s*''([^'']+)''\s*;','tokens','once');
                if ~isempty(tok)
                    name = tok{1};
                    return
                end
            end
        end

        % =================================================================
        % Small helpers
        % =================================================================

        function r = root()
            here = fileparts(mfilename('fullpath'));   %tests/helpers
            r = fileparts(fileparts(here));
        end

        function writeText(f,txt)
            fid = fopen(f,'w');
            assert(fid > 0,'Cannot write %s',f);
            closer = onCleanup(@() fclose(fid));
            fwrite(fid,txt,'char');
            clear closer
        end

        function removeDir(d)
            if exist(d,'dir') == 7
                try
                    rmdir(d,'s');
                catch
                end
            end
        end

        function deleteIfExists(f)
            if isfile(f)
                delete(f);
            end
        end
    end
end
