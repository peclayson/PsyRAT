classdef PsyRATGammaSsrhoStanStub < handle
    % Stand-in for MatlabStan's stan() and the fit object it returns, for
    % tests that run the real engine arm of Gamma design 21 without CmdStan.
    %
    % The engine (psyrat_computevarcomp, case 21, Gamma family) hands every
    % marginal fit to MatlabStan's stan() and reads the chain files of the
    % fit object it gets back. install() puts a one-line stan.m first on the
    % path. That function records the arguments of each call in the base
    % workspace and returns an object of this class, whose chain files are
    % written by PsyRATGammaSsrhoFakeFit.writeChains with the sampler
    % settings the engine asked for. Apart from the version lookup and the
    % checks described next, everything else is the real code: the option
    % checks, the data preparation, the orchestrator and its stages.
    %
    % THE TWO INSTALLATION CHECKS. The engine accepts only the pinned CmdStan
    % release (psyrat_require_min_cmdstan) and only the bundled stan()
    % (psyrat_cmdstan_bundle_active). This class provides neither, so install()
    % replaces both checks for the test. useRealCheck() puts one of them back;
    % TestGammaSsrhoEngine uses it to verify that each check refuses the
    % stand-in. The checks themselves are tested in TestCmdstanDiscovery,
    % TestCmdStanInstallReady and TestV240Pin. The version that is recorded
    % with a result (psyrat_detect_cmdstan_version) is a stand-in as well and
    % always reads 2.36.0.
    %
    % WHAT THE FILES ARE. As for PsyRATGammaSsrhoFakeFit: data-generating
    % parameter values plus a small jitter, not a posterior sample. A test
    % built on this class can say which calls were made, with which
    % settings, and what was stored where. It cannot say anything about the
    % method.
    %
    % Use
    %   prob = PsyRATGammaSsrhoStanStub.install(testCase, prob, script);
    %   REL = psyrat_computevarcomp('data', PsyRATGammaSsrhoStanStub.table(prob), ...);
    %   calls = PsyRATGammaSsrhoStanStub.calls();   % one struct per stan() call
    %
    % script is a cell array with the faults of each call, as for
    % PsyRATGammaSsrhoFakeFit ({} for none). One fault is handled here
    % instead: exit, a vector with one exit code per chain. That call returns
    % a real StanFit (constructed with no arguments, so no CmdStan runs)
    % whose chain processes (PsyRATFakeChainProcess) have already stopped
    % with those codes, with every chain of code 0 marked loaded, as
    % MatlabStan's callback would; no chain file is written.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties
        output_file            % chain files, in chain order (as StanFit)
        model                  % struct; holds what the engine reads from it
        exit_value = 0
    end

    methods
        function obj = PsyRATGammaSsrhoStanStub(files, args)
            obj.output_file = files;
            obj.model = struct('model_code', {args.model_code}, 'data', args.data, ...
                'stan_home', args.stan_home);
        end

        function block(obj)
            % The build lease must already be free at the chain wait.
            lease = psyrat_gamma_ssrho_build_lock(obj.model.stan_home,0); %#ok<NASGU>
        end

        function out = print(~)
            % No sampler summary exists for stand-in files. The engine then
            % builds its convergence table from the chain headers alone.
            out = {};
        end

        function varargout = extract(~, varargin) %#ok<STOUT>
            error('PsyRATGammaSsrhoStanStub:extract', ...
                'The stand-in fit holds no extracted draws.');
        end
    end

    methods (Static)
        function prob = install(testCase, prob, script)
            % Puts the stand-in stan() first on the path for this test and
            % returns the problem in the participant order the engine will
            % use (see table).
            if nargin < 3
                script = {};
            end
            prob = PsyRATGammaSsrhoStanStub.reorder(prob);
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            fid = fopen(fullfile(folder, 'stan.m'), 'w');
            fprintf(fid, 'function fit = stan(varargin)\n');
            fprintf(fid, '%%Stand-in for MatlabStan''s stan(), written by PsyRATGammaSsrhoStanStub.\n');
            fprintf(fid, 'fit = PsyRATGammaSsrhoStanStub.run(varargin{:});\nend\n');
            fclose(fid);
            % Use an inert installation fixture for the production lock
            % resolver. The version stub avoids executing any compiler.
            cmdstan = fullfile(folder,'cmdstan-fixture');
            mkdir(fullfile(cmdstan,'bin'));
            writelines('# Inert CmdStan fixture',fullfile(cmdstan,'makefile'));
            fid = fopen(fullfile(folder,'psyrat_detect_cmdstan_version.m'),'w');
            fprintf(fid,['function [v,home,ranok] = psyrat_detect_cmdstan_version\n' ...
                'v = ''2.36.0''; home = getenv(''PSYRAT_TEST_CMDSTAN_PATH''); ranok = true;\nend\n']);
            fclose(fid);
            % The two installation checks (see the class help).
            fid = fopen(fullfile(folder,'psyrat_require_min_cmdstan.m'),'w');
            fprintf(fid,['function [ok,home] = psyrat_require_min_cmdstan(varargin)\n' ...
                'ok = true; home = getenv(''PSYRAT_TEST_CMDSTAN_PATH'');\nend\n']);
            fclose(fid);
            fid = fopen(fullfile(folder,'psyrat_cmdstan_bundle_active.m'),'w');
            fprintf(fid,['function [ok,detail] = psyrat_cmdstan_bundle_active\n' ...
                'ok = true; detail = '''';\nend\n']);
            fclose(fid);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            % Public-wrapper tests use the no-Desktop scratch fallback.
            % Never create stand-in artifacts in the user's Desktop folder.
            homevar = 'HOME';
            if ispc
                homevar = 'USERPROFILE';
            end
            previous = getenv(homevar);
            setenv(homevar,folder);
            testCase.addTeardown(@() setenv(homevar,previous));
            previousCmdStan = getenv('PSYRAT_TEST_CMDSTAN_PATH');
            setenv('PSYRAT_TEST_CMDSTAN_PATH',cmdstan);
            testCase.addTeardown(@() setenv('PSYRAT_TEST_CMDSTAN_PATH',previousCmdStan));
            state = struct('problem', prob, 'script', {script}, 'calls', {{}});
            assignin('base', 'PSYRAT_TEST_G21_STAN', state);
            testCase.addTeardown(@() evalin('base', 'clear PSYRAT_TEST_G21_STAN'));
        end

        function useRealCheck(name)
            % Puts one installation check of the toolbox back, by removing
            % its stand-in from the folder that install() put on the path.
            standin = which(name);
            assert(strcmp(fileparts(standin), fileparts(which('stan'))), ...
                'PsyRATGammaSsrhoStanStub:noStandIn', '%s has no stand-in to remove.', name);
            delete(standin);
            rehash
            clear(name)
            % A second install() in the same test would leave its own copy.
            assert(contains(which(name), fullfile('subroutines', 'installation')), ...
                'PsyRATGammaSsrhoStanStub:standInRemains', '%s is still a stand-in.', name);
        end

        function fit = run(varargin)
            % What the stand-in stan() does: record the call, write the
            % chain files for the requested settings, return the fit.
            state = evalin('base', 'PSYRAT_TEST_G21_STAN');
            args = struct();
            for k = 1:2:numel(varargin) - 1
                args.(varargin{k}) = varargin{k + 1};
            end
            try
                lease = psyrat_gamma_ssrho_build_lock(args.stan_home,0); %#ok<NASGU>
                error('PsyRATStub:unlockedBuild','stan() was invoked without the build lease.');
            catch err
                if ~strcmp(err.identifier,'psyrat_gamma_ssrho:cmdstanBuildBusy')
                    rethrow(err);
                end
            end
            state.calls{end + 1} = args;
            number = numel(state.calls);
            assignin('base', 'PSYRAT_TEST_G21_STAN', state);
            fault = struct();
            if numel(state.script) >= number && ~isempty(state.script{number})
                fault = state.script{number};
            end
            if isfield(fault, 'throw') && ~isempty(fault.throw)
                error(fault.throw, 'The stand-in fit was told to fail before sampling.');
            end
            if isfield(fault, 'exit') && ~isempty(fault.exit)
                fit = PsyRATGammaSsrhoStanStub.exitedFit(fault.exit);
                return
            end
            % The settings a chain-file header would record. A setting the
            % engine did not pass is written as -1, so that a missing
            % argument cannot look like the requested value.
            att = struct('number', number, 'chains', args.chains, 'warmup', args.warmup, ...
                'saved', args.iter, 'seed', args.seed, 'delta', -1, 'max_depth', -1, ...
                'init', -1, 'sig_figs', -1);
            if isfield(args, 'control') && isstruct(args.control)
                if isfield(args.control, 'delta'), att.delta = args.control.delta; end
                if isfield(args.control, 'max_depth'), att.max_depth = args.control.max_depth; end
            end
            if isfield(args, 'init'), att.init = args.init; end
            if isfield(args, 'sig_figs'), att.sig_figs = args.sig_figs; end
            files = PsyRATGammaSsrhoFakeFit.writeChains(args.working_dir, state.problem, att, fault);
            fit = PsyRATGammaSsrhoStanStub(files, args);
        end

        function fit = exitedFit(codes)
            % A real StanFit whose chain processes have already stopped with
            % the given exit codes. The caller's random stream is restored
            % after construction.
            saved = rng;
            fit = StanFit();
            rng(saved);
            C = numel(codes);
            procs = PsyRATFakeChainProcess.make(C);
            for c = 1:C
                procs(c).running = false;
                procs(c).exitValue = codes(c);
                procs(c).stdout = {sprintf('stand-in console line of chain %d', c)};
            end
            fit.processes = procs;
            loaded = nan(1, C);
            loaded(codes(:)' == 0) = 1;
            fit.loaded = loaded;
        end

        function list = calls()
            % The arguments of every stan() call so far, one struct each.
            state = evalin('base', 'PSYRAT_TEST_G21_STAN');
            list = state.calls;
        end

        function labels = labels(n)
            % Participant labels that are neither numbers nor in sorted
            % order: label k belongs to participant k of the problem as it
            % was simulated.
            pool = {'P-117'; 'P-003'; 'P-052'; 'P-090'; 'P-008'; 'P-041'; 'P-200'; 'P-015'; ...
                'P-066'; 'P-071'; 'P-002'; 'P-133'};
            labels = cell(n, 1);
            for k = 1:n
                labels{k} = sprintf('%s-%02d', pool{mod(k - 1, numel(pool)) + 1}, ceil(k / numel(pool)));
            end
        end

        function prob = reorder(prob)
            % The engine numbers participants in the sorted order of their
            % labels. This returns the same problem with its participants
            % renumbered that way: data rows grouped by the new index, and
            % the person-effect columns of the stand-in draws permuted to
            % match. prob.labels lists the labels in the new order and
            % prob.raw the moderator on the scale of the input file.
            N = double(prob.data.NSUB);
            [sorted, order] = sort(PsyRATGammaSsrhoStanStub.labels(N));   % new index k is old participant order(k)
            newof = zeros(N, 1);
            newof(order) = 1:N;
            d = prob.data;
            [id, at] = sort(newof(double(d.ID(:))));     % stable: trial order kept within participant
            for name = {'TRL', 'Xdim_vec', 'meas1', 'meas2'}
                v = d.(name{1})(:);
                d.(name{1}) = v(at);
            end
            d.ID = id;
            prob.data = d;
            % Person effects: columns 'r_id.<p>.<ev>' of the draws.
            row = prob.row;
            for ev = 1:4
                for k = 1:N
                    from = strcmp(prob.names, sprintf('r_id.%d.%d', order(k), ev));
                    to = strcmp(prob.names, sprintf('r_id.%d.%d', k, ev));
                    row(to) = prob.row(from);
                end
            end
            prob.row = row;
            prob.rho = prob.rho(order);
            prob.labels = sorted;
            z = accumarray(id, d.Xdim_vec, [N 1], @(v) v(1));
            prob.raw = 40 + 7 * z;       % for example an age in years
        end

        function T = table(prob)
            % The long-format input table of a reordered problem: one row
            % per single-trial score, with the columns id, meas, event and
            % dim1. The file is ordered by trial, then by participant in a
            % scrambled order, with the two events alternating which comes
            % first, so it is sorted by neither participant nor event.
            % Within a participant and event the trial order is kept,
            % because the engine pairs the two events by position, and
            % every participant's first row is an 'error' row, because the
            % engine takes the event order from the first row it meets.
            d = prob.data;
            N = double(d.NSUB);
            T = double(d.NTRL);
            n = 2 * numel(d.ID);
            id = cell(n, 1); meas = zeros(n, 1); event = cell(n, 1); dim1 = zeros(n, 1);
            scrambled = [N:-2:1, (1 + mod(N, 2)):2:N];
            at = 0;
            for t = 1:T
                for p = scrambled
                    row = find(d.ID == p & d.TRL == t);
                    assert(isscalar(row), 'The stand-in table needs balanced data.');
                    names = {'error', 'correct'};
                    values = [d.meas1(row), d.meas2(row)];
                    if mod(t, 2) == 0
                        names = fliplr(names);
                        values = fliplr(values);
                    end
                    for e = 1:2
                        at = at + 1;
                        id{at} = prob.labels{p};
                        meas(at) = values(e);
                        event{at} = names{e};
                        dim1(at) = prob.raw(p);
                    end
                end
            end
            T = table(id, meas, event, dim1, 'VariableNames', {'id', 'meas', 'event', 'dim1'});
        end
    end
end
