classdef PsyRATGammaSsrhoFakeFit < handle
    % Stand-in for the CmdStan marginal fit of Gamma design 21.
    %
    % The orchestrator of Gamma design 21 (psyrat_gamma_ssrho_fit) asks a
    % function handle to run the marginal fit and reads the chain files it
    % returns. This class supplies that handle without CmdStan. It writes
    % chain files in CmdStan's output format for a small simulated data
    % set, records the settings each call received, and can be told to
    % damage a file or to make a call fail, so that the retry rules can be
    % tested one property at a time.
    %
    % WHAT THE FILES ARE. The "draws" are the data-generating parameter
    % values plus a small independent normal jitter per saved iteration.
    % They are not a posterior sample. They are finite, they move in every
    % chain, and they are consistent with the data, which is all the
    % orchestrator's checks need in order to pass. Nothing statistical may
    % be concluded from a result computed on them: the tests that use this
    % class check which stage ran, with which settings, and what was
    % recorded.
    %
    % Use
    %   prob = PsyRATGammaSsrhoFakeFit.problem(2101, 12, 10);
    %   fake = PsyRATGammaSsrhoFakeFit(folder, prob);
    %   fake.Script = {struct('divergent', true), struct()};   % call 1, call 2
    %   R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
    %
    % A whole stand-in result, in the layout the toolbox stores:
    %   [REL, R] = PsyRATGammaSsrhoFakeFit.result(folder, 'complete');
    %
    % Faults of one call (fields of its Script element, all optional):
    %   divergent  true: one divergent transition in chain 1
    %   nofooter   true: chain 1 lacks CmdStan's timing footer
    %   header     struct, setting name -> text written in place of the
    %              requested value in every chain (for example sig_figs '6'),
    %              or '' to leave the setting out of the header
    %   nfiles     number of chain files to return (default: all)
    %   version    cell array with one entry per chain: the CmdStan version
    %              written in that file as 'major.minor.patch', or '' to
    %              leave the version out (default: '2.36.0' in every chain)
    %   throw      error identifier to raise in place of running the fit
    %   exit       vector with one exit code per chain, at least one of them
    %              nonzero: the call returns no chain files, these codes,
    %              and a failure text, as the toolbox's run function does
    %              when a CmdStan chain process exits with an error code
    %              (psyrat_gamma_ssrho_wait)
    %   vanish     true: chain 1's file is deleted before the call returns,
    %              so that reading it fails as an unreadable file would
    %   garble     true: the fifth saved draw of chain 1 has a field that is
    %              not a number (the reader raises
    %              psyrat_gamma_ssrho:csvRow)
    %   dupheader  true: the column header of chain 1 names its first
    %              column twice (the reader raises
    %              psyrat_gamma_ssrho:csvHeader)
    %
    % Without the exit fault a call returns exit code 0 for every chain and
    % an empty failure text.
    %
    % The uniforms method raises UniformErrorId, by default the identifier
    % of a numerical failure of the conditional stage, because that is the
    % only kind of error the stage turns into a failed attempt.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties
        Folder                 % where the chain files are written
        Problem                % struct from PsyRATGammaSsrhoFakeFit.problem
        Script = {}            % faults of each call of run, in call order
        Calls = {}             % the settings struct each call received
        UniformErrorsLeft = 0  % number of uniform requests that still raise
        UniformErrorId = 'psyrat_gamma_ssrho:stage2Numerical' % identifier they raise
        UniformCalls = 0       % number of uniform requests answered
        Prefix = 'fake-gamma21'% key prefix of the uniforms method
    end

    methods
        function obj = PsyRATGammaSsrhoFakeFit(folder, problem)
            obj.Folder = folder;
            obj.Problem = problem;
        end

        function out = run(obj, att)
            % The function handle the orchestrator calls: one marginal fit.
            obj.Calls{end + 1} = att;
            fault = struct();
            if numel(obj.Script) >= numel(obj.Calls) && ~isempty(obj.Script{numel(obj.Calls)})
                fault = obj.Script{numel(obj.Calls)};
            end
            if isfield(fault, 'throw') && ~isempty(fault.throw)
                error(fault.throw, 'The stand-in fit was told to fail before sampling.');
            end
            if isfield(fault, 'exit') && ~isempty(fault.exit)
                % A chain process that exited with an error code: no files.
                codes = double(fault.exit(:)');
                bad = find(codes ~= 0);
                %All-zero codes would pair a clean exit with no files and
                %a failure text, which the wait never returns: a test
                %that asks for it has a mistake.
                assert(~isempty(bad), 'PsyRATGammaSsrhoFakeFit:exitFault', ...
                    'The exit fault needs at least one nonzero exit code.');
                failure = sprintf('CmdStan chain %s of the stand-in fit exited with code %s.', ...
                    strjoin(arrayfun(@num2str, bad, 'UniformOutput', false), ', '), ...
                    strjoin(arrayfun(@num2str, codes(bad), 'UniformOutput', false), ', '));
                out = struct('files', {{}}, 'call', numel(obj.Calls), ...
                    'exit_codes', codes, 'failure', failure);
                return
            end
            folder = fullfile(obj.Folder, sprintf('call%d', numel(obj.Calls)));
            files = PsyRATGammaSsrhoFakeFit.writeChains(folder, obj.Problem, att, fault);
            if isfield(fault, 'vanish') && isequal(fault.vanish, true)
                delete(files{1});
            end
            out = struct('files', {files}, 'call', numel(obj.Calls), ...
                'exit_codes', zeros(1, att.chains), 'failure', '');
        end

        function u = uniforms(obj, chain, draw)
            % A uniform source for spec.ufun. It raises UniformErrorId while
            % UniformErrorsLeft is positive (the conditional stage stops at
            % the first failed request, so each stage uses up one), and
            % otherwise returns the toolbox's deterministic stream.
            if obj.UniformErrorsLeft > 0
                obj.UniformErrorsLeft = obj.UniformErrorsLeft - 1;
                error(obj.UniformErrorId, 'The stand-in uniform source was told to fail.');
            end
            obj.UniformCalls = obj.UniformCalls + 1;
            N = double(obj.Problem.data.NSUB);
            u = psyrat_gamma_ssrho_uniform(obj.Prefix, double(obj.Problem.data.NTRL), ...
                chain, draw, 0:N);
        end
    end

    methods (Static)
        function prob = problem(seed, nsub, npairs)
            % Simulated two-event data of nsub participants with npairs
            % trial pairs each, from the Gamma location-scale model with a
            % participant-level moderator and one Gaussian-copula residual
            % correlation per participant.
            %
            % Returns a struct with
            %   data  - the Stan data struct the orchestrator takes
            %   names - column names of a chain file, in file order
            %   row   - the data-generating value of every column
            %   rho   - the participants' residual correlations
            s = RandStream('mt19937ar', 'Seed', seed);
            N = nsub; T = npairs;
            z = randn(s, N, 1);
            z = (z - mean(z)) / std(z);                 % standardized moderator
            mu_offset = log([10 12]);
            ls_offset = log([3 3.5]);
            b = [0.02 -0.03]; b_sigma = [0.01 -0.02];
            b_dim = [0.05 0.03]; b_sigma_dim = [0.03 -0.02];
            sd_id = [0.25 0.30 0.15 0.20]; sd_trl = [0.08 0.10];
            cor_p = 0.5; cor_i = 0.3;
            % Person effects: the two mean effects correlate cor_p.
            e = randn(s, N, 4);
            r_id = [e(:, 1), cor_p * e(:, 1) + sqrt(1 - cor_p^2) * e(:, 2), e(:, 3), e(:, 4)] .* sd_id;
            t = randn(s, T, 2);
            r_trl = [t(:, 1), cor_i * t(:, 1) + sqrt(1 - cor_i^2) * t(:, 2)] .* sd_trl;
            rho = tanh(0.4 + 0.25 * randn(s, N, 1));
            ID = repelem((1:N)', T);
            TRL = repmat((1:T)', N, 1);
            zobs = z(ID);
            % Correlated normal scores, then Gamma quantiles of each event.
            g = randn(s, N * T, 2);
            g(:, 2) = rho(ID) .* g(:, 1) + sqrt(1 - rho(ID).^2) .* g(:, 2);
            u = 0.5 * erfc(-g / sqrt(2));
            meas = zeros(N * T, 2);
            for ev = 1:2
                mu = exp(mu_offset(ev) + b(ev) + zobs * b_dim(ev) + r_id(ID, ev) + r_trl(TRL, ev));
                sd = exp(ls_offset(ev) + b_sigma(ev) + zobs * b_sigma_dim(ev) + r_id(ID, ev + 2));
                % Gamma with mean mu and SD sd: shape (mu/sd)^2, scale sd^2/mu.
                meas(:, ev) = gammaincinv(u(:, ev), (mu ./ sd).^2) .* sd.^2 ./ mu;
            end
            data = struct('NOBS', N * T, 'NSUB', N, 'NTRL', T, 'KDIM', 1, 'ID', ID, 'TRL', TRL, ...
                'Xdim_vec', zobs, 'meas1', meas(:, 1), 'meas2', meas(:, 2), ...
                'mu_offset', mu_offset, 'log_sigma_offset', ls_offset);

            % Column names in CmdStan's order (matrices column by column).
            names = {'lp__', 'accept_stat__', 'stepsize__', 'treedepth__', 'n_leapfrog__', ...
                'divergent__', 'energy__', 'b.1', 'b.2', 'b_sigma.1', 'b_sigma.2', ...
                'b_dim1.1', 'b_dim2.1', 'b_sigma_dim1.1', 'b_sigma_dim2.1', ...
                'sd_id.1', 'sd_id.2', 'sd_id.3', 'sd_id.4', 'sd_trl.1', 'sd_trl.2'};
            row = [-100, 0.9, 0.1, 4, 15, 0, 110, b, b_sigma, b_dim, b_sigma_dim, sd_id, sd_trl];
            for ev = 1:4
                for p = 1:N
                    names{end + 1} = sprintf('r_id.%d.%d', p, ev); %#ok<AGROW>
                end
            end
            row = [row, reshape(r_id, 1, [])];
            for ev = 1:2
                for k = 1:T
                    names{end + 1} = sprintf('r_trl.%d.%d', k, ev); %#ok<AGROW>
                end
            end
            row = [row, reshape(r_trl, 1, []), cor_p, cor_i];
            names = [names, {'cor_p', 'cor_i'}];
            prob = struct('data', data, 'names', {names}, 'row', row, 'rho', rho, 'seed', seed);
        end

        function [REL, R] = result(folder, kind)
            % A result struct, in the layout psyrat_computevarcomp stores
            % for Gamma analysis 21, around a record computed by the real
            % orchestrator on stand-in chains (problem(2101, 12, 10), two
            % chains, 100 warmup and 200 saved iterations, seed 4242).
            %
            % kind: 'complete', 'retried' (complete after a margins retry),
            % 'margins_failed' or 'conditional_failed'. folder is where the
            % stand-in chain files of a first request are written. Each
            % kind is computed once per MATLAB session.
            %
            % The participant labels are neither numbers nor sorted, so a
            % table that pairs a coefficient with the wrong participant
            % cannot pass by accident.
            persistent cache prob
            if isempty(cache)
                cache = struct();
                prob = PsyRATGammaSsrhoFakeFit.problem(2101, 12, 10);
            end
            if ~isfield(cache, kind)
                fake = PsyRATGammaSsrhoFakeFit(folder, prob);
                spec = struct('seed', 4242, 'chains', 2, 'warmup', 100, 'saved', 200);
                switch kind
                    case 'complete'
                    case 'retried'
                        fake.Script = {struct('divergent', true), struct()};
                    case 'margins_failed'
                        fake.Script = {struct('nfiles', 0), struct('nfiles', 0)};
                    case 'conditional_failed'
                        fake.UniformErrorsLeft = 2;
                        spec.ufun = @fake.uniforms;
                    otherwise
                        error('PsyRATGammaSsrhoFakeFit:kind', 'Unknown kind of result: %s.', kind);
                end
                one = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
                want = kind;
                if strcmp(kind, 'retried')
                    want = 'complete';
                end
                assert(strcmp(one.status, want), 'The stand-in fit ended as %s.', one.status);
                cache.(kind) = one;
            end
            R = cache.(kind);
            N = double(prob.data.NSUB);
            labels = {'P-117'; 'P-003'; 'P-052'; 'P-090'; 'P-008'; 'P-041'; 'P-200'; 'P-015'; ...
                'P-066'; 'P-071'; 'P-002'; 'P-133'};
            z = accumarray(double(prob.data.ID(:)), double(prob.data.Xdim_vec(:)), [N 1], @(v) v(1));
            pairs = accumarray(double(prob.data.ID(:)), 1, [N 1]);
            info = table(labels, (1:N)', z, pairs, pairs, pairs, ...
                'VariableNames', {'id', 'id2', 'z1', 'trls1', 'trls2', 'trls'});
            REL = struct('analysis', 'ic_diff_dynrel_sserrvar_rho', 'family', 'gamma', 'gammascale', 2, ...
                'ndim', 1, 'dim_names', {{'age'}}, 'seed', 4242, 'engine', 'cmdstan', 'nchains', 2, ...
                'nwarmup', 100, 'nsampling', 200, 'niter', 300, 'filename', 'stand-in.csv', ...
                'events', {{'error'; 'correct'}}, 'diff_names', {{'error', 'correct'}});
            REL.out = struct('ssrho', {{R}}, 'ssinfo', {{info}}, 'labels', {{'all'}});
            % A convergence table that passes the early-workflow check, as
            % psyrat_checkconv reads it.
            REL.out.conv = struct('data', {{{'name', 'n_eff', 'r_hat'; 'b[1]', 812, 1.002}}});
            REL = psyrat_checkconv(REL);
            REL.out.conv.ndivergent = 0;
        end

        function files = writeChains(folder, prob, att, fault)
            % Writes att.chains chain files in CmdStan's output format with
            % the settings of att in their headers, and returns their paths
            % in chain order.
            if nargin < 4
                fault = struct();
            end
            if ~isfolder(folder)
                mkdir(folder);
            end
            K = numel(prob.names);
            nfiles = att.chains;
            if isfield(fault, 'nfiles') && ~isempty(fault.nfiles)
                nfiles = fault.nfiles;
            end
            files = cell(1, nfiles);
            for c = 1:nfiles
                % One stream per call and chain, so files are reproducible
                % and chains differ.
                s = RandStream('mt19937ar', 'Seed', prob.seed + 1000 * att.number + c);
                X = repmat(prob.row, att.saved, 1);
                X(:, 8:K) = X(:, 8:K) + 1e-4 * randn(s, att.saved, K - 7);
                X(:, 1) = -100 + randn(s, att.saved, 1);      % lp__
                X(:, 7) = 110 + randn(s, att.saved, 1);       % energy__
                if c == 1 && isfield(fault, 'divergent') && isequal(fault.divergent, true)
                    X(3, 6) = 1;
                end
                head = struct('num_samples', sprintf('%d', att.saved), ...
                    'num_warmup', sprintf('%d', att.warmup), 'save_warmup', 'false (Default)', ...
                    'thin', '1 (Default)', 'delta', sprintf('%.15g', att.delta), ...
                    'max_depth', sprintf('%d', att.max_depth), 'id', sprintf('%d', c), ...
                    'init', sprintf('%.15g', att.init), 'seed', sprintf('%d', att.seed), ...
                    'sig_figs', sprintf('%d', att.sig_figs));
                if isfield(fault, 'header') && isstruct(fault.header)
                    for name = fieldnames(fault.header)'
                        head.(name{1}) = fault.header.(name{1});
                    end
                end
                files{c} = fullfile(folder, sprintf('fake_output-%d.csv', c));
                fid = fopen(files{c}, 'w');
                closer = onCleanup(@() fclose(fid));
                version = '2.36.0';
                if isfield(fault, 'version') && iscell(fault.version) && numel(fault.version) >= c
                    version = fault.version{c};
                end
                if ~isempty(version)
                    part = strsplit(version, '.');
                    fprintf(fid, '# stan_version_major = %s\n# stan_version_minor = %s\n# stan_version_patch = %s\n', ...
                        part{1}, part{2}, part{3});
                end
                fprintf(fid, '# model = fake_gamma21_margins_model\n# method = sample (Default)\n');
                for name = fieldnames(head)'
                    if ~isempty(head.(name{1}))
                        fprintf(fid, '#   %s = %s\n', name{1}, head.(name{1}));
                    end
                end
                names = prob.names;
                if c == 1 && isfield(fault, 'dupheader') && isequal(fault.dupheader, true)
                    names{2} = names{1};
                end
                fprintf(fid, '%s\n', strjoin(names, ','));
                fprintf(fid, '# Adaptation terminated\n# Step size = 0.1\n');
                fmt = [repmat('%.15g,', 1, K - 1), '%.15g\n'];
                body = sprintf(fmt, X');
                if c == 1 && isfield(fault, 'garble') && isequal(fault.garble, true)
                    draws = strsplit(body(1:end - 1), newline);
                    fields = strsplit(draws{5}, ',');
                    fields{2} = 'x';
                    draws{5} = strjoin(fields, ',');
                    body = [strjoin(draws, newline) newline];
                end
                fprintf(fid, '%s', body);
                if ~(c == 1 && isfield(fault, 'nofooter') && isequal(fault.nofooter, true))
                    fprintf(fid, '# \n#  Elapsed Time: 1 seconds (Warm-up)\n');
                    fprintf(fid, '#                1 seconds (Sampling)\n');
                    fprintf(fid, '#                2 seconds (Total)\n# \n');
                end
                clear closer
            end
        end
    end
end
