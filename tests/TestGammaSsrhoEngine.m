classdef TestGammaSsrhoEngine < PsyRATTestBase
    % The engine arm of Gamma design 21: psyrat_computevarcomp, case 21,
    % Gamma family. No CmdStan.
    %
    % WHAT IS PINNED
    % Gamma design 21 reports each participant's generalizability (G) and
    % dependability (D) of the difference between two events measured on
    % the same trials at one visit, with a participant-level moderator and
    % a participant-specific residual (Gaussian-copula) correlation. Its
    % estimator is fixed (psyrat_gamma_ssrho_policy): a marginal CmdStan
    % fit with set sampler options, then two stages computed from the chain
    % files, with one retry shared by the stages (psyrat_gamma_ssrho_fit).
    % The engine arm is the only place where that estimator meets the
    % toolbox's data preparation and CmdStan, so these tests pin
    %   1. what is handed to CmdStan: the frozen marginal program, the data
    %      in the order the later stages assume, and the frozen sampler
    %      options, on the first attempt and on the retry;
    %   2. what is stored: the stage record, and a participant table whose
    %      rows are the participants of the fit in the same order, so that
    %      no coefficient can be shown beside another participant's label;
    %   3. that a failed stage comes back as a record without a result, and
    %      that a fit which cannot run raises its own error;
    %   4. what the stored record says about the evaluated configuration.
    %
    % HOW THE REAL ENGINE RUNS WITHOUT CMDSTAN
    % PsyRATGammaSsrhoStanStub puts a stand-in for MatlabStan's stan()
    % first on the path. It records its arguments and returns a fit whose
    % chain files are stand-ins (data-generating values plus jitter, not a
    % posterior sample). It also replaces the CmdStan version lookup and the
    % two checks that allow only the pinned CmdStan and the bundled stan().
    % Two tests put these checks back, one at a time, and verify that each
    % refuses the stand-in. Everything else is the real code. No number in
    % these tests says anything about the method.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testTheFitIsHandedOverWithTheFrozenProgramDataAndSettings(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            REL = localRun(t, prob);
            t.assertEqual(REL.out.ssrho{1}.status, 'complete');
            calls = PsyRATGammaSsrhoStanStub.calls();
            t.assertNumElements(calls, 1, 'a run that passes is fitted once');
            c = calls{1};

            % The sampler options of the frozen method, and the request.
            P = psyrat_gamma_ssrho_policy();
            t.verifyEqual(c.chains, 2);
            t.verifyEqual(c.warmup, 100);
            t.verifyEqual(c.iter, 200);
            t.verifyEqual(c.seed, 4242);
            t.verifyEqual(c.init, P.sampler.init_radius);
            t.verifyEqual(c.sig_figs, P.sampler.sig_figs);
            t.verifyEqual(c.control.delta, P.sampler.adapt_delta);
            t.verifyEqual(c.control.max_depth, P.sampler.max_depth);
            t.verifyEqual(sort(fieldnames(c.control)), {'delta'; 'max_depth'});
            t.verifyTrue(isequal(c.file_overwrite, true));
            for absent = {'threads_per_chain', 'num_threads', 'adapt_delta', 'max_treedepth', 'native', 'gamma21_build_guard'}
                t.verifyFalse(isfield(c, absent{1}), ['not passed to the sampler: ' absent{1}]);
            end

            % The program is the marginal program of the frozen method,
            % byte for byte: the committed model text of Gamma analysis 19.
            golden = fileread(fullfile(t.projectRoot(), 'tests', 'golden', 'stan', ...
                'dynrel_gamma_ls_diff_sserr_rescor_onefacet.stan'));
            t.verifyEqual(sprintf('%s\n', c.model_code{:}), golden);
            t.verifyEqual(REL.stan_in{1}, c.model_code);

            % The data: trial pairs of each participant in the order of
            % the sorted labels, the first event of the file as event 1.
            d = c.data;
            want = prob.data;
            t.verifyEqual(double(d.NSUB), 12);
            t.verifyEqual(double(d.NTRL), 10);
            t.verifyEqual(double(d.NOBS), 120);
            t.verifyEqual(double(d.KDIM), 1);
            t.verifyEqual(double(d.ID(:)), double(want.ID(:)));
            t.verifyEqual(double(d.TRL(:)), double(want.TRL(:)));
            t.verifyEqual(d.meas1(:), want.meas1(:));
            t.verifyEqual(d.meas2(:), want.meas2(:));
            t.verifyEqual(d.Xdim_vec(:), want.Xdim_vec(:), 'AbsTol', 1e-12);
            % Centering of the two submodels, from the data and the
            % default reference dispersion.
            priors = psyrat_default_priors();
            mu = log([mean(want.meas1), mean(want.meas2)]);
            t.verifyEqual(d.mu_offset(:)', mu, 'AbsTol', 1e-14);
            t.verifyEqual(d.log_sigma_offset(:)', mu + 0.5 * (log(2) - priors.gamma.nu_center), ...
                'AbsTol', 1e-14);
            for absent = {'grainsize', 'seq'}
                t.verifyFalse(isfield(d, absent{1}), 'no within-chain threading data');
            end
        end

        function testTheRealProviderCheckRefusesTheStandIn(t)
            % The other tests replace both installation checks. Each real
            % check, put back alone, stops the engine before stan() is
            % called. Here the reason is that this stan() is not the
            % bundled one.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            PsyRATGammaSsrhoStanStub.useRealCheck('psyrat_cmdstan_bundle_active');
            t.verifyError(@() localRun(t, prob), 'PsyRAT:cmdstanProvider');
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls());
        end

        function testTheRealReleaseCheckRefusesTheStandIn(t)
            % Here the reason is that this installation is not the pinned
            % CmdStan release. The same check gives the same identifier for a
            % stan() that is not the bundled one, so the message is read too.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            PsyRATGammaSsrhoStanStub.useRealCheck('psyrat_require_min_cmdstan');
            refusal = [];
            try
                localRun(t, prob);
            catch refusal
            end
            t.assertClass(refusal, 'MException');
            t.verifyEqual(refusal.identifier, 'PsyRAT:cmdstanVersion');
            t.verifySubstring(refusal.message, 'requires the official release file');
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls());
        end

        function testExclusiveBuildLeaseTracksCanonicalInstallation(t)
            PsyRATGammaSsrhoStanStub.install(t,localProblem());
            root = getenv('PSYRAT_TEST_CMDSTAN_PATH');
            prefix = fileparts(root);
            other = fullfile(prefix,'separate-installation');
            mkdir(other);
            first = psyrat_gamma_ssrho_build_lock(root,0);
            second = psyrat_gamma_ssrho_build_lock(other,0); %#ok<NASGU>
            t.verifyError(@() psyrat_gamma_ssrho_build_lock(fullfile(root,'bin','..'),0), ...
                'psyrat_gamma_ssrho:cmdstanBuildBusy');
            files = dir(fullfile(prefix,'.psyrat-cmdstan-build-locks','cmdstan-*.lock'));
            t.verifyNumElements(files,2);
            t.verifyEqual([files.bytes],[0 0]);
            clear first
            again = psyrat_gamma_ssrho_build_lock(root,0); %#ok<NASGU>
            installed = dir(root);
            t.verifyEqual(sort(setdiff({installed.name},{'.','..'})),{'bin','makefile'});
        end

        function testBuildLockRefusesExistingNonregularEntry(t)
            PsyRATGammaSsrhoStanStub.install(t,localProblem());
            root = getenv('PSYRAT_TEST_CMDSTAN_PATH');
            canonical = char(java.io.File(root).getCanonicalPath());
            if ismac || ispc
                canonical = lower(canonical);
            end
            digest = psyrat_gamma_ssrho_sha256(unicode2native(canonical,'UTF-8'));
            path = fullfile(fileparts(root),'.psyrat-cmdstan-build-locks',['cmdstan-' digest '.lock']);
            mkdir(path);
            t.verifyError(@() psyrat_gamma_ssrho_build_lock(root,0), ...
                'psyrat_gamma_ssrho:buildLockUnavailable');
            t.verifyTrue(isfolder(path));
        end

        function testTheResultIsStoredWithItsParticipantsInTheOrderOfTheFit(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            REL = localRun(t, prob);

            t.verifyEqual(REL.analysis, 'ic_diff_dynrel_sserrvar_rho');
            t.verifyEqual(REL.family, 'gamma');
            t.verifyEqual(REL.gammascale, 2);
            t.verifyEqual(REL.ndim, 1);
            t.verifyEqual(REL.diff_names(:)', {'error', 'correct'});
            t.verifyEqual(REL.out.labels, {'none'});
            t.verifyEqual(sort(fieldnames(REL.out)), sort({'ssrho'; 'ssinfo'; 'dimz'; 'ntrials'; ...
                'elabels'; 'glabels'; 'conv'; 'labels'}));
            t.assertNumElements(REL.out.ssrho, 1);
            t.assertNumElements(REL.out.ssinfo, 1);
            t.verifyEqual(REL.out.ntrials, 10);
            t.verifyEqual(REL.out.elabels(:)', {'error', 'correct'});

            % The stage record is the orchestrator's, computed on the data
            % the engine prepared.
            R = REL.out.ssrho{1};
            t.verifyEqual(R.nsub, 12);
            t.verifyEqual(R.npairs, repmat(10, 12, 1));
            t.verifyFalse(R.retried);
            t.verifyEqual(R.margins.settings.seed, 4242);

            % Row r of the participant table is participant r of the fit:
            % its label is the r-th sorted label, and its moderator value
            % is that participant's own, standardized over participants.
            info = REL.out.ssinfo{1};
            t.verifyEqual(info.id, prob.labels);
            t.verifyEqual(double(info.id2(:)'), 1:12);
            z = (prob.raw - mean(prob.raw)) / std(prob.raw);
            t.verifyEqual(info.z1, z, 'AbsTol', 1e-12);
            t.verifyEqual(R.z, z, 'AbsTol', 1e-12);
            t.verifyEqual(info.trls1, repmat(10, 12, 1));
            t.verifyEqual(info.trls2, repmat(10, 12, 1));
            % The moderator values are also stored on their own, one per
            % participant in the same order: the field the other dynamic
            % designs store. No output of this design reads it, so it is
            % checked here and nowhere else.
            t.assertNumElements(REL.out.dimz, 1);
            t.verifyEqual(REL.out.dimz{1}(:), z(:), 'AbsTol', 1e-12);

            % The summary and the report read it. A label is looked up in
            % the input file, so the check does not use the stored order.
            S = psyrat_dynrel_summary(REL);
            T = S.strata.ssrel_table;
            t.verifyEqual(height(T), 12);
            t.verifyTrue(all(isfinite(T.gen_pt)) && all(isfinite(T.dep_pt)));
            file = PsyRATGammaSsrhoStanStub.table(prob);
            for r = [1 5 12]
                rows = strcmp(file.id, T.id{r});
                raw = unique(file.dim1(rows));
                t.assertNumElements(raw, 1);
                t.verifyEqual(T.z1(r), (raw - mean(prob.raw)) / std(prob.raw), 'AbsTol', 1e-12, T.id{r});
            end

            % One convergence table of the marginal fit is stored. Stand-in
            % chain files have no sampler summary, so its only row is the
            % engine's "unavailable" marker. The names the design's
            % convergence code monitors are read from the chain-file headers
            % and kept in the table's record: the population parameters of
            % the marginal program, and neither the participant effects nor
            % any residual correlation (none is a parameter of this program).
            t.assertNumElements(REL.out.conv.data, 1);
            conv = REL.out.conv.data{1};
            t.verifyEqual(conv(2:end, 1), {'convergence_unavailable'});
            monitored = conv{1, 8}.expected_names;
            t.verifyEqual(conv{1, 8}.completeness_source, 'chain_csv_headers');
            for prefix = {'lp__', 'b', 'b_sigma', 'b_dim', 'b_sigma_dim', 'sd_id', 'sd_trl', 'cor_p', 'cor_i'}
                starts = strncmp(monitored, prefix{1}, numel(prefix{1}));
                t.verifyTrue(any(starts), ['monitored: ' prefix{1}]);
            end
            t.verifyFalse(any(strncmp(monitored, 'r_id', 4)), 'participant effects are not in the list');
            t.verifyFalse(any(contains(monitored, 'rescor') | contains(monitored, 'rho')));

            % Convergence codes 57 (Gamma analysis 19) and 65 (this design)
            % list the same names, because both designs fit the same
            % marginal program, so no stored value tells the two codes
            % apart. The code at the call site is what keeps the designs
            % distinguishable in the source, and it is pinned here: one call
            % with code 65, in the block that stores this design's record.
            src = fileread(fullfile(t.projectRoot(), 'subroutines', 'estimation', 'psyrat_computevarcomp.m'));
            call = strfind(src, 'psyrat_storeconv(fit,65)');
            store = strfind(src, 'REL.out.ssrho{end+1} = ssrho;');
            t.assertNumElements(call, 1);
            t.assertNumElements(store, 1);
            t.verifyTrue(call > store && call - store < 2000, ...
                'code 65 is passed where the record of this design is stored');
        end

        function testTheSingleRetryRunsThroughTheEngine(t)
            % Margins that fail their checks once are fitted once more with
            % the retry settings of the frozen method, and never a third
            % time.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), {struct('divergent', true), struct()});
            REL = localRun(t, prob);
            P = psyrat_gamma_ssrho_policy();
            calls = PsyRATGammaSsrhoStanStub.calls();
            t.assertNumElements(calls, 2);
            t.verifyEqual(calls{2}.warmup, P.sampler.retry_iter_factor * 100);
            t.verifyEqual(calls{2}.iter, P.sampler.retry_iter_factor * 200);
            t.verifyEqual(calls{2}.control.delta, P.sampler.retry_adapt_delta);
            t.verifyEqual(calls{2}.control.max_depth, P.sampler.max_depth);
            t.verifyEqual(calls{2}.seed, 4243);
            t.verifyEqual(calls{2}.init, P.sampler.init_radius);
            t.verifyEqual(calls{2}.sig_figs, P.sampler.sig_figs);
            t.verifyEqual(calls{2}.model_code, calls{1}.model_code);
            t.verifyEqual(calls{2}.data, calls{1}.data);
            first = calls{1}.working_dir;
            retry = calls{2}.working_dir;
            t.verifyNotEqual(first,retry);
            t.verifyEqual(fileparts(first),fileparts(retry));
            t.verifyTrue(isfile(fullfile(first,'fake_output-1.csv')));
            t.verifyTrue(isfile(fullfile(retry,'fake_output-1.csv')));
            R = REL.out.ssrho{1};
            t.verifyEqual(R.status, 'complete');
            t.verifyTrue(R.retried);
            t.verifyEqual([R.attempts.passed], [false true true]);
            t.verifyEqual(R.margins.settings.number, 2);
        end

        function testSameSeedAndSharedArtifactRootKeepSeparateRuns(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            root = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            original = PsyRATGammaSsrhoStanStub.table(prob);
            changed = original;
            changed.meas = 1.01 * original.meas;
            first = localRunIn(root,original);
            a = PsyRATGammaSsrhoStanStub.calls();
            a = a{1};
            retained = fullfile(a.working_dir,'fake_output-1.csv');
            firstBytes = fileread(retained);
            second = localRunIn(root,changed);
            b = PsyRATGammaSsrhoStanStub.calls();
            b = b{2};
            t.verifyEqual(a.seed,b.seed);
            t.verifyNotEqual(a.data.meas1,b.data.meas1);
            t.verifyNotEqual(a.working_dir,b.working_dir);
            [~,attrib] = fileattrib(root);
            t.verifyEqual(fileparts(a.working_dir),attrib.Name);
            t.verifyEqual(fileparts(b.working_dir),attrib.Name);
            t.verifyEqual(fileread(retained),firstBytes);
            t.verifyNotEqual(first.out.ssrho{1}.input_sha256,second.out.ssrho{1}.input_sha256);
        end

        function testFailedStagesComeBackAsARecordWithoutAResult(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('divergent', true), struct('divergent', true)});
            REL = localRun(t, prob);
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 2, 'never a third fit');
            R = REL.out.ssrho{1};
            t.verifyEqual(R.status, 'margins_failed');
            t.verifyFalse(isfield(R, 'rho'));
            % The participants are still listed, without any number.
            t.verifyEqual(REL.out.ssinfo{1}.id, prob.labels);
            S = psyrat_dynrel_summary(REL);
            t.verifyTrue(all(isnan(S.strata.ssrel_table.gen_pt)));
            t.verifySubstring(strjoin(psyrat_gamma_ssrho_lines(S)', ' '), 'Estimand: none reported');
            t.assertNumElements(REL.out.conv.data, 1);
        end

        function testAChainThatExitsWithAnErrorCodeIsAFailedAttempt(t)
            % The engine does not wait for the draws of a chain that exited
            % with an error code of its own (StanFit.block() would stop the
            % run); the attempt fails and the retry follows.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('exit', [0 1]), struct()});
            REL = localRun(t, prob);
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 2);
            R = REL.out.ssrho{1};
            t.verifyEqual(R.status, 'complete');
            t.verifyTrue(R.retried);
            t.verifyEqual(R.attempts(1).detail.reasons, {'chain exit'});
            t.verifySubstring(R.attempts(1).error, ...
                'CmdStan chain 2 of the Gamma 21 marginal fit exited with code 1');
            t.verifySubstring(R.attempts(1).error, 'stand-in console line of chain 2');
        end

        function testChainsThatFailOnBothAttemptsLeaveNoResult(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('exit', [1 1]), struct('exit', [0 3])});
            REL = localRun(t, prob);
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 2, 'never a third fit');
            R = REL.out.ssrho{1};
            t.verifyEqual(R.status, 'margins_failed');
            t.verifySubstring(R.message, 'exited with code 3');
            % No chain file exists to summarize, so the convergence table is
            % a placeholder that says why.
            t.assertNumElements(REL.out.conv.data, 1);
            conv = REL.out.conv.data{1};
            t.verifyEqual(conv(2, 1:3), {'convergence_unavailable', 0, Inf});
            meta = psyrat_diagnostic_metadata(conv);
            t.verifyTrue(meta.degraded);
            t.verifySubstring(meta.degradation_reason, 'exited with code 3');
            S = psyrat_dynrel_summary(REL);
            t.verifyTrue(all(isnan(S.strata.ssrel_table.gen_pt)));
        end

        function testAChainStoppedFromOutsideRaisesThroughTheEngine(t)
            % Exit code 137 is 128 + 9: the chain process was killed from
            % outside, which says nothing about the draws. The wait raises
            % psyrat_gamma_ssrho:chainInterrupted, and the error reaches the
            % caller of the engine with that identifier; no retry is spent.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('exit', [0 137]), struct()});
            t.verifyError(@() localRun(t, prob), 'psyrat_gamma_ssrho:chainInterrupted');
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 1, 'no retry is spent on it');
        end

        function testAFitThatCannotRunRaisesItsOwnError(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('throw', 'PsyRATStub:cannotRun')});
            t.verifyError(@() localRun(t, prob), 'PsyRATStub:cannotRun');
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 1, 'no retry is spent on it');
            lease = psyrat_gamma_ssrho_build_lock(getenv('PSYRAT_TEST_CMDSTAN_PATH'),0); %#ok<NASGU>
        end

        function testTheStoredRecordSaysWhatWasEvaluated(t)
            % The engine supplies the two facts the orchestrator cannot
            % see: whether the priors are the defaults and whether the run
            % was threaded. The CmdStan version comes from the chain files.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            ev = localRun(t, prob).out.ssrho{1}.evaluated;
            t.verifyTrue(ev.default_priors);
            t.verifyTrue(ev.unthreaded);
            t.verifyEqual(ev.cmdstan_version, '2.36.0');
            t.verifyFalse(ev.matched, '12 participants with 10 pairs are not the evaluated configuration');
            t.verifyTrue(ev.complete_pairs == false && ev.participants == false);

            % Any prior that changes the marginal program or its centering
            % makes the priors "not default".
            custom = psyrat_default_priors();
            custom.gamma.nu_center = custom.gamma.nu_center + 0.1;
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            ev = localRun(t, prob, 'priors', custom).out.ssrho{1}.evaluated;
            t.verifyFalse(ev.default_priors);

            % A prior of another model family changes neither, so the
            % priors of this fit are still the defaults.
            other = psyrat_default_priors();
            other.single.sig_u = 2 * other.single.sig_u;
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            REL = localRun(t, prob, 'priors', other);
            t.verifyTrue(REL.out.ssrho{1}.evaluated.default_priors);
            first = PsyRATGammaSsrhoStanStub.calls();
            golden = fileread(fullfile(t.projectRoot(), 'tests', 'golden', 'stan', ...
                'dynrel_gamma_ls_diff_sserr_rescor_onefacet.stan'));
            t.verifyEqual(sprintf('%s\n', first{1}.model_code{:}), golden);
        end

    end
end

%==========================================================================
function prob = localProblem()
% 12 participants with 10 trial pairs each, as simulated.
persistent cached
if isempty(cached)
    cached = PsyRATGammaSsrhoFakeFit.problem(2101, 12, 10);
end
prob = cached;
end

function REL = localRun(t, prob, varargin)
% Runs the real engine on the input table of the problem.
out = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
REL = localRunIn(out,PsyRATGammaSsrhoStanStub.table(prob),varargin{:});
end

function REL = localRunIn(out, data, varargin)
args = [{'data', data, 'chains', 2, 'warmup', 100, ...
    'sampling', 200, 'seed', 4242, 'showgui', 0, 'verbose', 1, 'sserrvar', 2, 'diffest', 2, ...
    'diffwpcov', 2, 'diffrescor', 2, 'dynrel', 2, 'ssrescor', 2, 'family', 'gamma', ...
    'gammascale', 2, 'cmdstanoutdir', out}, varargin];
[~, REL] = evalc('psyrat_computevarcomp(args{:})');
end
