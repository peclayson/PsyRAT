classdef TestGammaSsrhoFit < PsyRATTestBase
    % Tests of the three-stage orchestrator of Gamma design 21
    % (psyrat_gamma_ssrho_fit) and of the scorer that works on its stored
    % result (psyrat_gamma_ssrho_rescore). No CmdStan.
    %
    % WHAT IS AND IS NOT TESTED HERE. The marginal fit is replaced by a
    % stand-in (tests/helpers/PsyRATGammaSsrhoFakeFit.m) that writes chain
    % files in CmdStan's output format for a small simulated data set. The
    % "draws" in those files are the data-generating values plus a small
    % jitter; they are not a posterior sample. Everything after the fit is
    % the real code: the row reader, the marginal checks, the conditional
    % hierarchy, the components and the scorer.
    %
    % So these tests establish the CONTROL FLOW of the frozen method:
    % which stage runs, how often, with which sampler settings, on which
    % saved iterations, and what is recorded when a stage fails. They say
    % nothing about whether the estimates are right. The numerical kernels
    % are compared with the feasibility study's reference values in
    % TestGammaSsrhoKernels and TestGammaSsrhoDiagnostics, and the whole
    % estimator is compared with the archived pilot fits and with a fresh
    % CmdStan fit in the recorded cluster checks.
    %
    % The frozen rule under test: one numerical retry per fit, shared by
    % the stages. Margins that fail are fitted once more (twice the warmup
    % and saved iterations, target acceptance 0.95, another seed). If the
    % margins passed first time and the conditional stage fails, that stage
    % is repeated once on the same margins with 64 retained draws per chain
    % and the doubled grid. Nothing is done a third time. If neither retry
    % was used, the scorer may recompute unusable coefficients at higher
    % integration orders.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testACompleteRunRecordsWhatItDid(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            [R, info] = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());

            testCase.verifyEqual(R.status, 'complete');
            testCase.verifyEmpty(R.message);
            testCase.verifyFalse(R.retried);
            testCase.verifyEqual(R.policy_version, 'gamma21-freeze-v1');

            % One fit, with the frozen settings of a first attempt. The
            % numbers are written out here on purpose: this is a second
            % statement of the frozen values, independent of the policy file.
            testCase.verifyEqual(numel(fake.Calls), 1);
            testCase.verifyEqual(fake.Calls{1}, struct('number', 1, 'chains', 2, 'warmup', 100, ...
                'saved', 200, 'seed', 4242, 'delta', 0.90, 'max_depth', 10, 'init', 0.1, 'sig_figs', 15));
            testCase.verifyEqual(info.call, 1, 'The second output is what the fit function returned.');

            testCase.verifyEqual({R.attempts.stage}, {'margins', 'conditional'});
            testCase.verifyEqual([R.attempts.attempt], [1 1]);
            testCase.verifyEqual([R.attempts.passed], [true true]);

            % Retained draws: 32 equally spaced saved iterations per chain,
            % first and last included, in chain order.
            sel = psyrat_gamma_ssrho_thin(200, 32);
            testCase.verifyEqual(sel([1 2 3 32]), [1 7 13 200]);
            testCase.verifyEqual(R.keys.chain, [ones(32, 1); 2 * ones(32, 1)]);
            testCase.verifyEqual(R.keys.draw, [sel'; sel']);

            % Each retained draw is identified by the hash of its raw line
            % in the chain file, and each file by its own hash.
            rows = []; hashes = {};
            for c = 1:2
                one = psyrat_gamma_ssrho_csvrows(info.files{c});
                rows = [rows; one.draws(sel, :)]; %#ok<AGROW>
                hashes = [hashes; one.linehash(sel)]; %#ok<AGROW>
                testCase.verifyEqual(R.margins.files(c).sha256, one.sha256);
                testCase.verifyEqual(R.margins.files(c).name, sprintf('fake_output-%d.csv', c));
            end
            testCase.verifyEqual(R.linehash, hashes);
            testCase.verifyEqual(R.margins.settings.number, 1);
            testCase.verifyTrue(R.margins.diagnostics.passed);

            % The stored draws are exactly what the stages return for those
            % rows with the toolbox's own uniform stream, which is keyed by
            % the analysis seed and the fitted number of pairs.
            P = psyrat_gamma_ssrho_policy();
            par = psyrat_gamma_ssrho_params(one.names, rows, prob.data);
            ufun = @(c, j) psyrat_gamma_ssrho_uniform('psyrat-gamma21/4242', 10, c, j, 0:12);
            S = psyrat_gamma_ssrho_stage2(par, R.keys, prob.data, ufun, P.cond, false);
            testCase.verifyTrue(S.passed);
            testCase.verifyEqual(R.rho, S.rho);
            testCase.verifyEqual(R.hyper, S.hyper);
            testCase.verifyEqual(R.mass, S.mass);
            testCase.verifyEqual(R.conditional.statistic, S.statistic);
            testCase.verifyFalse(R.conditional.isretry);
            testCase.verifyEqual(R.conditional.grid, [720 96 60]);
            testCase.verifyEqual(R.conditional.ref_grid, [1440 192 120]);
            testCase.verifyEqual(R.conditional.retained, 64);
            C = psyrat_gamma_ssrho_stage3(par, S.rho, [16 24]);
            testCase.verifyTrue(isequaln(R.comp, C));
            testCase.verifyEqual(R.par.own, par.own);
            testCase.verifyEqual(R.z, par.z);
            testCase.verifySubstring(R.uniform_source, 'psyrat-gamma21/4242');

            % What the data were.
            testCase.verifyEqual(R.nsub, 12);
            testCase.verifyEqual(R.npairs, 10 * ones(12, 1));
            testCase.verifyEqual(R.fitted_pairs, 10);
            testCase.verifyTrue(~isempty(regexp(R.input_sha256, '^[0-9a-f]{64}$', 'once')));
        end

        function testFailedMarginsAreFittedOnceMoreWithTheRetrySettings(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true), struct()};
            [R, info] = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());

            testCase.verifyEqual(R.status, 'complete');
            testCase.verifyTrue(R.retried);
            testCase.verifyEqual(numel(fake.Calls), 2);
            % The retry: twice the iterations, target acceptance 0.95 and
            % another seed. Everything else is unchanged.
            testCase.verifyEqual(fake.Calls{2}, struct('number', 2, 'chains', 2, 'warmup', 200, ...
                'saved', 400, 'seed', 4243, 'delta', 0.95, 'max_depth', 10, 'init', 0.1, 'sig_figs', 15));
            testCase.verifyEqual(info.call, 2);

            testCase.verifyEqual({R.attempts.stage}, {'margins', 'margins', 'conditional'});
            testCase.verifyEqual([R.attempts.attempt], [1 2 1]);
            testCase.verifyEqual([R.attempts.passed], [false true true]);
            testCase.verifySubstring(R.attempts(1).error, 'divergences');
            testCase.verifyEqual(R.attempts(1).detail.chain(1).divergences, 1);
            testCase.verifyEqual(R.margins.settings.number, 2, ...
                'The margins that are kept are those of the accepted attempt.');

            % The conditional stage works on the accepted margins: 32 of
            % their 400 saved iterations per chain.
            sel = psyrat_gamma_ssrho_thin(400, 32);
            testCase.verifyEqual(R.keys.draw, [sel'; sel']);
            testCase.verifyFalse(R.conditional.isretry);

            % The retry is spent, so the scorer may not use its own.
            sc = psyrat_gamma_ssrho_rescore(R, 10);
            testCase.verifyFalse(sc.can_retry);
        end

        function testTheRetrySeedCanBeChosen(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true), struct('divergent', true)};
            spec = localSpec();
            spec.retry_seed = 777;
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
            testCase.verifyEqual(fake.Calls{2}.seed, 777);
            testCase.verifyEqual(R.status, 'margins_failed');
        end

        function testMarginsThatFailTwiceGiveNoResult(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true), struct('divergent', true), struct()};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());

            testCase.verifyEqual(R.status, 'margins_failed');
            testCase.verifyEqual(numel(fake.Calls), 2, 'Nothing is fitted a third time.');
            testCase.verifyTrue(R.retried);
            testCase.verifyEqual({R.attempts.stage}, {'margins', 'margins'});
            testCase.verifyEqual([R.attempts.passed], [false false]);
            testCase.verifySubstring(R.message, 'divergences');
            % No participant correlation and no component is stored, so
            % nothing downstream can report a number for this fit.
            testCase.verifyFalse(any(isfield(R, {'rho', 'comp', 'keys', 'conditional', 'hyper'})));
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(R, 10), 'psyrat_gamma_ssrho:rescoreStatus');
        end

        function testAFailedConditionalStageIsRepeatedOnceOnTheSameMargins(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.UniformErrorsLeft = 1;
            spec = localSpec();
            spec.ufun = @fake.uniforms;
            spec.uniform_label = 'stand-in stream of the test';
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);

            testCase.verifyEqual(R.status, 'complete');
            testCase.verifyEqual(numel(fake.Calls), 1, 'The margins are not fitted again.');
            testCase.verifyTrue(R.retried);
            testCase.verifyEqual({R.attempts.stage}, {'margins', 'conditional', 'conditional'});
            testCase.verifyEqual([R.attempts.attempt], [1 1 2]);
            testCase.verifyEqual([R.attempts.passed], [true false true]);
            % The failure is recorded with its message.
            testCase.verifyEqual(R.attempts(2).error, 'The stand-in uniform source was told to fail.');

            % The repeat keeps 64 saved iterations per chain and uses the
            % doubled grid, checked against the finest one.
            sel = psyrat_gamma_ssrho_thin(200, 64);
            testCase.verifyEqual(R.keys.draw, [sel'; sel']);
            testCase.verifyTrue(R.conditional.isretry);
            testCase.verifyEqual(R.conditional.grid, [1440 192 120]);
            testCase.verifyEqual(R.conditional.ref_grid, [1800 240 150]);
            testCase.verifyEqual(R.conditional.retained, 128);
            testCase.verifyEqual(size(R.rho), [128 12]);
            testCase.verifyEqual(size(R.mass), [128 120]);
            testCase.verifyEqual(R.uniform_source, 'stand-in stream of the test');

            sc = psyrat_gamma_ssrho_rescore(R, 10);
            testCase.verifyFalse(sc.can_retry);
        end

        function testAConditionalStageThatFailsTwiceGivesNoResult(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.UniformErrorsLeft = 5;
            spec = localSpec();
            spec.ufun = @fake.uniforms;
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);

            testCase.verifyEqual(R.status, 'conditional_failed');
            testCase.verifyEqual(numel(fake.Calls), 1);
            testCase.verifyEqual({R.attempts.stage}, {'margins', 'conditional', 'conditional'});
            testCase.verifyEqual([R.attempts.passed], [true false false]);
            testCase.verifyEqual(fake.UniformErrorsLeft, 3, 'Exactly two conditional attempts were made.');
            testCase.verifyTrue(R.retried);
            testCase.verifyFalse(any(isfield(R, {'rho', 'comp', 'keys', 'conditional', 'hyper'})));
            testCase.verifyNotEmpty(R.message);
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(R, 10), 'psyrat_gamma_ssrho:rescoreStatus');
        end

        function testOnceTheRetryIsSpentOnTheMarginsTheConditionalStageRunsOnce(testCase)
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true), struct()};
            fake.UniformErrorsLeft = 5;
            spec = localSpec();
            spec.ufun = @fake.uniforms;
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);

            testCase.verifyEqual(R.status, 'conditional_failed');
            testCase.verifyEqual(numel(fake.Calls), 2);
            testCase.verifyEqual({R.attempts.stage}, {'margins', 'margins', 'conditional'});
            testCase.verifyEqual([R.attempts.passed], [false true false]);
            testCase.verifyEqual(fake.UniformErrorsLeft, 4, 'Exactly one conditional attempt was made.');
        end

        function testOnlyANumericalFailureOfStage2SpendsTheRetry(testCase)
            % An error of another kind in the conditional stage is a
            % software fault. It stops the fit with its own identifier, and
            % the stage is not repeated.
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.UniformErrorsLeft = 1;
            fake.UniformErrorId = 'PsyRATGammaSsrhoFakeFit:uniforms';
            spec = localSpec();
            spec.ufun = @fake.uniforms;
            testCase.verifyError(@() psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec), ...
                'PsyRATGammaSsrhoFakeFit:uniforms');
            testCase.verifyEqual(numel(fake.Calls), 1);
            testCase.verifyEqual(fake.UniformCalls, 0, 'The conditional stage was not repeated.');

            % A uniform source that breaks its contract is raised the same way.
            fake = localFake(testCase, prob);
            spec.ufun = @(chain, draw) 0.5 * ones(1, 3);
            testCase.verifyError(@() psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec), ...
                'psyrat_gamma_ssrho:stage2Uniforms');
        end

        function testAChainProcessThatExitsWithAnErrorCodeSpendsTheRetry(testCase)
            % CmdStan exits with code 1 when it cannot sample, for example
            % when no initial value is accepted. The frozen worker counts
            % any positive exit code as a failed marginal attempt.
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('exit', [0 1]), struct()};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());
            testCase.verifyEqual(R.status, 'complete');
            testCase.verifyTrue(R.retried);
            testCase.verifyEqual(numel(fake.Calls), 2);
            testCase.verifyEqual([R.attempts(1:2).passed], [false true]);
            testCase.verifyEqual(R.attempts(1).detail.reasons, {'chain exit'});
            testCase.verifySubstring(R.attempts(1).error, 'exited with code 1');

            % Failed chains on both attempts: no result, and the message
            % gives the reason of the last attempt.
            fake = localFake(testCase, prob);
            fake.Script = {struct('exit', [1 1]), struct('exit', [0 2])};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());
            testCase.verifyEqual(R.status, 'margins_failed');
            testCase.verifyEqual(numel(fake.Calls), 2);
            testCase.verifyEqual(R.margins.settings.number, 2);
            testCase.verifyEqual(R.attempts(2).detail.reasons, {'chain exit'});
            testCase.verifySubstring(R.message, 'exited with code 2');
            testCase.verifyFalse(isfield(R, 'rho'));
        end

        function testAChainFileThatCannotBeOpenedIsRaised(testCase)
            % A file the fit reported that cannot be opened is a fault of
            % the system, not of the draws: it is raised with its own
            % identifier, and no retry is spent on it.
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('vanish', true), struct()};
            testCase.verifyError(@() psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec()), ...
                'psyrat_gamma_ssrho:csvOpen');
            testCase.verifyEqual(numel(fake.Calls), 1);
        end

        function testOutputThatCannotBeUsedIsAFailedAttemptWithItsReason(testCase)
            % Each row: a fault of the chain files, and words the recorded
            % reason must contain. None of them may raise an error: the
            % retry rule decides what follows.
            cases = {
                struct('header', struct('sig_figs', '6')),        'sig_figs'
                struct('header', struct('sig_figs', '')),         'sig_figs'
                struct('header', struct('init', '2')),            'init'
                struct('header', struct('delta', '0.8')),         'delta'
                struct('header', struct('max_depth', '12')),      'max_depth'
                struct('header', struct('num_warmup', '50')),     'num_warmup'
                struct('header', struct('num_samples', '150')),   'num_samples'
                struct('header', struct('id', '1')),              'chain id 2'
                struct('header', struct('seed', '99')),           'seed 99'
                struct('header', struct('thin', '2')),            'thinned'
                struct('header', struct('save_warmup', 'true')),  'warmup draws'
                struct('nofooter', true),                         'timing footer'
                struct('nfiles', 1),                              '1 chain files'
                struct('nfiles', 0),                              '0 chain files'
                struct('garble', true),                           'psyrat_gamma_ssrho:csvRow'
                struct('dupheader', true),                        'psyrat_gamma_ssrho:csvHeader'};
            prob = localProblem();
            for k = 1:size(cases, 1)
                fake = localFake(testCase, prob);
                fake.Script = {cases{k, 1}, cases{k, 1}};
                R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());
                label = sprintf('case %d (%s)', k, cases{k, 2});
                testCase.verifyEqual(R.status, 'margins_failed', label);
                testCase.verifyEqual(numel(fake.Calls), 2, label);
                testCase.verifyEqual([R.attempts.passed], [false false], label);
                testCase.verifyEqual(R.attempts(1).detail.reasons, {'files'}, label);
                testCase.verifySubstring(R.attempts(1).error, cases{k, 2}, label);
                testCase.verifySubstring(R.message, cases{k, 2}, label);
                testCase.verifyFalse(isfield(R, 'rho'), label);
            end

            % A file problem on the first attempt spends the retry like any
            % other failure, and a clean second attempt is accepted. That
            % holds for the reader's own damaged-file errors too: a row that
            % is not numbers and a header that names a column twice.
            for fault = {struct('nofooter', true), struct('garble', true), struct('dupheader', true)}
                fake = localFake(testCase, prob);
                fake.Script = {fault{1}, struct()};
                R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());
                label = char(fieldnames(fault{1}));
                testCase.verifyEqual(R.status, 'complete', label);
                testCase.verifyTrue(R.retried, label);
                testCase.verifyEqual(fake.Calls{2}.number, 2, label);
            end
        end

        function testAFitThatCannotRunRaisesItsOwnErrorAndSpendsNoRetry(testCase)
            % A missing CmdStan, a model that does not compile, or the
            % toolbox's emit-the-model-and-stop hook: none is a property of
            % the draws, so the error passes through and nothing is refitted.
            prob = localProblem();
            fake = localFake(testCase, prob);
            fake.Script = {struct('throw', 'PsyRAT:emitModelOnly'), struct()};
            testCase.verifyError(@() psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec()), ...
                'PsyRAT:emitModelOnly');
            testCase.verifyEqual(numel(fake.Calls), 1);
        end

        function testRequestsOutsideTheMethodAreRefusedBeforeAnyFit(testCase)
            prob = localProblem();
            d = prob.data;
            s = localSpec();
            short = d;                       % participant 1 with a single pair
            drop = find(d.ID == 1);
            drop = drop(2:end);
            for name = {'ID', 'TRL', 'Xdim_vec', 'meas1', 'meas2'}
                short.(name{1})(drop) = [];
            end
            cases = {
                localSet(d, 'meas1', 3, 0),            s, 'psyrat_gamma_ssrho:fitData'
                localSet(d, 'meas2', 5, NaN),          s, 'psyrat_gamma_ssrho:fitData'
                localSet(d, 'meas1', 7, -2),           s, 'psyrat_gamma_ssrho:fitData'
                localSet(d, 'Xdim_vec', 2, 9),         s, 'psyrat_gamma_ssrho:fitData'
                localSet(d, 'ID', 1, 99),              s, 'psyrat_gamma_ssrho:fitData'
                localSet(d, 'ID', 1, 1.5),             s, 'psyrat_gamma_ssrho:fitData'
                short,                                 s, 'psyrat_gamma_ssrho:fitData'
                setfield(d, 'KDIM', 2),                s, 'psyrat_gamma_ssrho:fitData'
                rmfield(d, 'TRL'),                     s, 'psyrat_gamma_ssrho:fitData'
                d, setfield(s, 'chains', 1),              'psyrat_gamma_ssrho:fitSpec'
                d, setfield(s, 'saved', 63),              'psyrat_gamma_ssrho:fitSpec'
                d, setfield(s, 'warmup', 0),              'psyrat_gamma_ssrho:fitSpec'
                d, setfield(s, 'seed', 1.5),              'psyrat_gamma_ssrho:fitSpec'
                d, rmfield(s, 'seed'),                    'psyrat_gamma_ssrho:fitSpec'
                d, setfield(s, 'retry_seed', 4242),       'psyrat_gamma_ssrho:fitSpec'
                d, setfield(s, 'ufun', 5),                'psyrat_gamma_ssrho:fitSpec'}; %#ok<SFLD>
            for k = 1:size(cases, 1)
                fake = localFake(testCase, prob);
                testCase.verifyError(@() psyrat_gamma_ssrho_fit(@fake.run, cases{k, 1}, cases{k, 2}), ...
                    cases{k, 3}, sprintf('case %d', k));
                testCase.verifyEmpty(fake.Calls, sprintf('case %d: no fit may be started', k));
            end
            % Preflight refuses participants who have trials of both events, but
            % not the same number of each. A low median count per cell draws only
            % a warning, so a participant with one trial of each event reaches
            % this check from the GUI as well (TestGammaSsrhoAdmission runs it
            % through the engine).
            % The refusal counts the participants affected and says what to
            % change.
            fake = localFake(testCase, prob);
            ME = [];
            try
                psyrat_gamma_ssrho_fit(@fake.run, short, s);
            catch ME
            end
            testCase.assertNotEmpty(ME, 'the single-pair participant is refused');
            testCase.verifySubstring(ME.message, '1 participant(s) contribute fewer than two');
            testCase.verifySubstring(ME.message, ['How to fix: remove the participants with ' ...
                'fewer than two trials of each event from the data.']);
            % 64 saved iterations per chain is the least the method can use.
            testCase.verifyEqual(psyrat_gamma_ssrho_thin(64, 64), 1:64);
        end

        function testTheEvaluatedConfigurationIsRecognizedCriterionByCriterion(testCase)
            % The calibrated spread flag may be issued only in the
            % configuration the feasibility study evaluated: 80 participants,
            % 24 or 40 complete pairs, four unthreaded chains, 750 warmup and
            % 500 saved iterations, default priors. The record is made
            % before any stage runs, so a fit that returns no files is
            % enough to read it.
            base = PsyRATGammaSsrhoFakeFit.problem(31, 80, 24);
            spec = struct('seed', 9, 'chains', 4, 'warmup', 750, 'saved', 500, ...
                'context', struct('default_priors', true, 'threaded', false, 'cmdstan_version', '2.36.0'));
            ev = localEvaluated(testCase, base, spec);
            testCase.verifyTrue(ev.matched);
            testCase.verifyEqual(ev.pairs, 24);
            % The version is not one of the criteria and is never taken
            % from the caller: these fits return no chain files, so none is
            % recorded.
            testCase.verifyEqual(ev.cmdstan_version, '');
            ev = localEvaluated(testCase, PsyRATGammaSsrhoFakeFit.problem(32, 80, 40), spec);
            testCase.verifyTrue(ev.matched);
            testCase.verifyEqual(ev.pairs, 40);

            % One departure at a time: that criterion, and only that one,
            % is false, and the configuration no longer matches.
            names = {'participants', 'complete_pairs', 'chains', 'warmup', 'saved', ...
                'default_priors', 'unthreaded'};
            unbalanced = base;
            row = find(base.data.ID == 5, 1);
            for name = {'ID', 'TRL', 'Xdim_vec', 'meas1', 'meas2'}
                unbalanced.data.(name{1})(row) = [];
            end
            ctx = spec.context;
            cases = {
                PsyRATGammaSsrhoFakeFit.problem(33, 79, 24), spec, 'participants'
                PsyRATGammaSsrhoFakeFit.problem(34, 80, 30), spec, 'complete_pairs'
                unbalanced,                                  spec, 'complete_pairs'
                base, setfield(spec, 'chains', 3),                 'chains'
                base, setfield(spec, 'warmup', 700),               'warmup'
                base, setfield(spec, 'saved', 600),                'saved'
                base, setfield(spec, 'context', setfield(ctx, 'default_priors', false)), 'default_priors'
                base, setfield(spec, 'context', setfield(ctx, 'threaded', true)),        'unthreaded'}; %#ok<SFLD>
            for k = 1:size(cases, 1)
                ev = localEvaluated(testCase, cases{k, 1}, cases{k, 2});
                label = sprintf('case %d (%s)', k, cases{k, 3});
                testCase.verifyFalse(ev.matched, label);
                got = cellfun(@(n) ev.(n), names);
                testCase.verifyEqual(names(~got), cases(k, 3), label);
            end
            ev = localEvaluated(testCase, unbalanced, spec);
            testCase.verifyTrue(isnan(ev.pairs), 'Unequal counts have no single number of pairs.');
            % Facts the caller did not establish count as not matched.
            ev = localEvaluated(testCase, base, rmfield(spec, 'context'));
            testCase.verifyFalse(ev.matched);
            testCase.verifyEqual(names(~cellfun(@(n) ev.(n), names)), {'default_priors', 'unthreaded'});
        end

        function testTheCmdStanVersionIsTheOneWrittenInTheChainFiles(testCase)
            % The version stored with a result is the record of what
            % produced the draws, and the calibrated spread decision is made
            % only for draws of the build the cutoffs were calibrated with or
            % of a build that reproduced the calibration.
            % So the version is read from the chain files of the marginal
            % fit that was analyzed, and from nowhere else.
            prob = localProblem();
            spec = localSpec();
            fake = localFake(testCase, prob);
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
            testCase.assertEqual(R.status, 'complete');
            testCase.verifyEqual(R.evaluated.cmdstan_version, '2.36.0');

            fake = localFake(testCase, prob);
            fake.Script = {struct('version', {{'2.35.1', '2.35.1'}})};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
            testCase.verifyEqual(R.evaluated.cmdstan_version, '2.35.1');

            % Files that disagree, a file without a version, and a part that
            % is not a whole number (the two files agree in the last case):
            % no version is recorded. A version the caller supplies is not a
            % record of the draws, so it does not fill the gap.
            spec.context = struct('cmdstan_version', '2.36.0');
            for versions = {{'2.36.0', '2.35.1'}, {'', '2.36.0'}, {'2.36.x', '2.36.x'}}
                fake = localFake(testCase, prob);
                fake.Script = {struct('version', {versions{1}})};
                R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
                testCase.verifyEqual(R.evaluated.cmdstan_version, '', strjoin(versions{1}, ' and '));
            end
            spec = rmfield(spec, 'context');

            % A retry: the version of the retried fit's files is the record,
            % whatever the first attempt's files said.
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true, 'version', {{'2.35.1', '2.35.1'}}), struct()};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
            testCase.assertEqual(R.status, 'complete');
            testCase.verifyEqual(R.evaluated.cmdstan_version, '2.36.0');
            fake = localFake(testCase, prob);
            fake.Script = {struct('divergent', true), struct('version', {{'', ''}})};
            R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
            testCase.assertEqual(R.status, 'complete');
            testCase.verifyEqual(R.evaluated.cmdstan_version, '', ...
                'The analyzed files record no version, although the first attempt''s files did.');
        end

        function testTheInputFingerprintFollowsTheDataAndTheRunIsSilent(testCase)
            prob = localProblem();
            spec = localSpec();
            hash = @(data) localFailFast(testCase, prob, data, spec);
            first = hash(prob.data);
            testCase.verifyEqual(hash(prob.data), first, 'Same data, same fingerprint.');
            testCase.verifyNotEqual(hash(localSet(prob.data, 'meas2', 17, prob.data.meas2(17) + 1e-9)), first);
            testCase.verifyNotEqual(hash(localSet(prob.data, 'meas1', 1, prob.data.meas1(1) + 1e-9)), first);
            testCase.verifyNotEqual(hash(setfield(prob.data, 'mu_offset', prob.data.mu_offset + 1e-9)), first); %#ok<SFLD>
            testCase.verifyNotEqual(hash(setfield(prob.data, 'log_sigma_offset', ...
                prob.data.log_sigma_offset + 1e-9)), first); %#ok<SFLD>

            % Nothing is printed unless asked for.
            fake = localFake(testCase, prob); %#ok<NASGU>
            fake.Script = {struct('nfiles', 0), struct('nfiles', 0)};
            data = prob.data; %#ok<NASGU>
            printed = evalc('psyrat_gamma_ssrho_fit(@fake.run, data, spec);');
            testCase.verifyEmpty(printed);
            fake = localFake(testCase, prob); %#ok<NASGU>
            fake.Script = {struct('nfiles', 0), struct('nfiles', 0)};
            spec.verbose = true;
            printed = evalc('psyrat_gamma_ssrho_fit(@fake.run, data, spec);');
            testCase.verifySubstring(printed, 'Gamma 21 margins, attempt 1');
            testCase.verifySubstring(printed, 'Gamma 21 margins, attempt 2');
        end

        function testScoringAStoredResult(testCase)
            R = localComplete(testCase);
            [sc, ss] = psyrat_gamma_ssrho_rescore(R, 10);
            testCase.verifyTrue(sc.can_retry);
            testCase.verifyEqual(sc.recomputed, 0);
            testCase.verifyEqual(sc.final_bad, 0);
            testCase.verifyEqual(size(sc.q), [3 12 2]);
            testCase.verifyTrue(all(isfinite(sc.q(:))));
            testCase.verifyTrue(isequaln(ss, R), 'Nothing is added when nothing had to be recomputed.');
            testCase.verifyEqual(sc.quantiles, [0.025 0.5 0.975]);

            % The coefficients are the frozen formulas applied to the stored
            % components (fine integration order).
            d = 9; p = 4; n = 10;
            err = R.comp.interaction(d, p) + R.comp.sumvar(d, p) - 2 * R.comp.cov(d, p, 2);
            G = R.comp.signal(d, p) / (R.comp.signal(d, p) + err / n);
            D = R.comp.signal(d, p) / (R.comp.signal(d, p) + (err + R.comp.trial(d, p)) / n);
            testCase.verifyEqual(squeeze(sc.coef(d, p, :))', [G D], 'AbsTol', 1e-14);
            % Dependability also counts the trial main effect, so it cannot
            % exceed generalizability, draw by draw.
            testCase.verifyTrue(all(all(sc.coef(:, :, 2) <= sc.coef(:, :, 1))));
            testCase.verifyTrue(all(all(sc.q(1, :, :) <= sc.q(2, :, :) & sc.q(2, :, :) <= sc.q(3, :, :))));

            % The number of pairs is chosen at scoring time: more pairs,
            % higher coefficients; one value per participant is allowed.
            more = psyrat_gamma_ssrho_rescore(R, 40);
            testCase.verifyTrue(all(more.coef(:) > sc.coef(:)));
            each = psyrat_gamma_ssrho_rescore(R, 10 * ones(12, 1));
            testCase.verifyTrue(isequaln(each.q, sc.q));
            mixed = psyrat_gamma_ssrho_rescore(R, [40; 10 * ones(11, 1)]);
            testCase.verifyEqual(mixed.q(:, 1, :), more.q(:, 1, :));
            testCase.verifyEqual(mixed.q(:, 2:end, :), sc.q(:, 2:end, :));

            % Another interval width changes the two end points only.
            wide = psyrat_gamma_ssrho_rescore(R, 10, 0.80);
            testCase.verifyEqual(wide.quantiles, [0.1 0.5 0.9], 'AbsTol', 1e-15);
            testCase.verifyEqual(wide.q(2, :, :), sc.q(2, :, :));
            testCase.verifyTrue(all(all(wide.q(1, :, :) >= sc.q(1, :, :) & wide.q(3, :, :) <= sc.q(3, :, :))));
        end

        function testTheScorerUsesItsHigherOrderRetryOnlyWhenTheFitDidNot(testCase)
            R = localComplete(testCase);
            base = psyrat_gamma_ssrho_rescore(R, 10);
            % Make one participant of one draw unusable at the two base
            % orders: the coarse and the fine covariance now disagree.
            d = 5; p = 3;
            bad = R;
            bad.comp.cov(d, p, 1) = bad.comp.cov(d, p, 1) + 0.5;

            [sc, ss] = psyrat_gamma_ssrho_rescore(bad, 10);
            testCase.verifyTrue(sc.can_retry);
            testCase.verifyEqual(sc.first_bad, 2, 'G and D of that participant and draw.');
            testCase.verifyEqual(sc.recomputed, 1, 'Only the affected participant of that draw.');
            testCase.verifyEqual(sc.final_bad, 0);
            testCase.verifyTrue(sc.retried);
            want = false(size(R.rho)); want(d, p) = true;
            testCase.verifyEqual(ss.comp.retry_done, want);
            testCase.verifyEqual(isfinite(ss.comp.cov_retry(:, :, 1)), want);
            testCase.verifyEqual(isfinite(ss.comp.cov_retry(:, :, 2)), want);
            % The higher orders integrate the same quantity, so the
            % recomputed value agrees with the stored fine value, and the
            % summary is that of the undamaged result.
            testCase.verifyEqual(ss.comp.cov_retry(d, p, 2), R.comp.cov(d, p, 2), 'AbsTol', 1e-6);
            testCase.verifyEqual(sc.q, base.q, 'AbsTol', 1e-6);
            testCase.verifyTrue(all(isfinite(sc.q(:))));
            % What was recomputed is kept, so a second scoring reuses it.
            [again, ss2] = psyrat_gamma_ssrho_rescore(ss, 10);
            testCase.verifyEqual(again.recomputed, 0);
            testCase.verifyTrue(isequaln(again.q, sc.q));
            testCase.verifyTrue(isequaln(ss2, ss));
            % A later need is added to what is already there.
            ss.comp.cov(7, 9, 1) = ss.comp.cov(7, 9, 1) + 0.5;
            [third, ss3] = psyrat_gamma_ssrho_rescore(ss, 10);
            testCase.verifyEqual(third.recomputed, 1);
            testCase.verifyEqual(third.final_bad, 0);
            want(7, 9) = true;
            testCase.verifyEqual(ss3.comp.retry_done, want);
            testCase.verifyEqual(isfinite(ss3.comp.cov_retry(:, :, 2)), want);
            testCase.verifyEqual(ss3.comp.cov_retry(d, p, :), ss.comp.cov_retry(d, p, :));

            % The same damage in a fit that already used its retry stays
            % unusable, and that participant's summary is unresolved: an
            % unusable draw could lie anywhere in [0, 1].
            spent = bad;
            spent.retried = true;
            [sc, ss] = psyrat_gamma_ssrho_rescore(spent, 10);
            testCase.verifyFalse(sc.can_retry);
            testCase.verifyEqual(sc.recomputed, 0);
            testCase.verifyEqual(sc.final_bad, 2);
            testCase.verifyFalse(isfield(ss.comp, 'cov_retry'));
            testCase.verifyTrue(all(all(isnan(sc.q(:, p, :)))));
            others = setdiff(1:12, p);
            testCase.verifyTrue(isequaln(sc.q(:, others, :), base.q(:, others, :)));
        end

        function testTheScorerRefusesAResultOfAnotherSpecification(testCase)
            R = localComplete(testCase);
            other = R;
            other.policy_version = 'gamma21-freeze-v0';
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(other, 10), 'psyrat_gamma_ssrho:rescorePolicy');
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(rmfield(R, 'policy_version'), 10), ...
                'psyrat_gamma_ssrho:rescorePolicy');
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(struct('status', 'margins_failed'), 10), ...
                'psyrat_gamma_ssrho:rescoreStatus');
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore([], 10), 'psyrat_gamma_ssrho:rescoreStatus');
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(R, 0), 'psyrat_gamma_ssrho:scorePairs');
            testCase.verifyError(@() psyrat_gamma_ssrho_rescore(R, [10 12]), 'psyrat_gamma_ssrho:scorePairs');
        end
    end
end

%==========================================================================
function prob = localProblem()
% One small simulated data set, shared by the tests: 12 participants with
% 10 trial pairs each.
persistent cached
if isempty(cached)
    cached = PsyRATGammaSsrhoFakeFit.problem(2101, 12, 10);
end
prob = cached;
end

function spec = localSpec()
spec = struct('seed', 4242, 'chains', 2, 'warmup', 100, 'saved', 200);
end

function fake = localFake(testCase, prob)
% A stand-in fit that writes its chain files into a folder removed when the
% test ends.
fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fake = PsyRATGammaSsrhoFakeFit(fx.Folder, prob);
end

function R = localComplete(testCase)
% A complete result of the shared data set, computed once per session.
persistent cached
if isempty(cached)
    prob = localProblem();
    fake = localFake(testCase, prob);
    cached = psyrat_gamma_ssrho_fit(@fake.run, prob.data, localSpec());
    assert(strcmp(cached.status, 'complete'), 'The shared stand-in fit did not complete.');
end
R = cached;
end

function data = localSet(data, field, index, value)
data.(field)(index) = value;
end

function ev = localEvaluated(testCase, prob, spec)
% The evaluated-configuration record of a run whose fit returns no files.
fake = localFake(testCase, prob);
fake.Script = {struct('nfiles', 0), struct('nfiles', 0)};
R = psyrat_gamma_ssrho_fit(@fake.run, prob.data, spec);
assert(strcmp(R.status, 'margins_failed'));
ev = R.evaluated;
end

function hex = localFailFast(testCase, prob, data, spec)
% The input fingerprint of a run whose fit returns no files.
fake = localFake(testCase, prob);
fake.Script = {struct('nfiles', 0), struct('nfiles', 0)};
R = psyrat_gamma_ssrho_fit(@fake.run, data, spec);
hex = R.input_sha256;
end
