classdef TestDodNativeHmcRecovery < PsyRATTestBase
    % Native HMC (engine = 3) recovery for the task-free four-event difference-of-differences
    % model (analysis 9; diffest = 3). This is a 4-cell location-scale model with person AND
    % trial random effects on both the location (cells 1-4) and the scale (cells 1-4): an 8-D
    % joint block per grouping factor via an 8x8 LKJ Cholesky (psyrat_corr_chol_lkj). Matches
    % psyrat_build_stan_dodiff.
    %
    % The data come from psyrat_sim_dod_native (tests/helpers): a balanced person x cell x
    % trial design with INDEPENDENT person-cell and trial-cell location effects, ONE set of
    % trial effects shared by all participants (as the model has), a per-cell residual, and
    % small per-cell scale random effects. The fit is compared with the effects that were
    % SIMULATED (their realized variances), not only with the planted values: the model must
    % recover the person-cell location variances (id_varcov diagonal), the per-cell residual
    % variances at the simulated mean of the scale effects (err_var_Cell), and the
    % difference-of-differences universe-score variance c' Sigma_id c, c = [1 -1 -1 1].
    % The trial variances (trl_varcov diagonal) are printed, not asserted, until a run has
    % calibrated a tolerance.
    %
    % Convergence is read first, inside psyrat_test_record_native_diagnostics, which skips the
    % test when the early R-hat/ESS check fails.
    %
    % Requires NO CmdStan (pure MATLAB hmcSampler + dlarray AD gradients); skips cleanly
    % (Incomplete) when either toolbox is absent. The 8-D person/trial blocks make this a
    % high-dimensional model, so it is slow and lives in tests/integration.

    methods (Test)
        function testRecoversTruth(testCase)
            av = psyrat_estimation_engines_available();
            testCase.assumeTrue(av.hmc, ...
                'Skipped: Statistics and Machine Learning Toolbox (hmcSampler) not available.');
            testCase.assumeTrue(av.ad, ...
                'Skipped: Deep Learning Toolbox (dlarray AD gradients) not available.');

            % ---- simulated data and the effects that were drawn ----
            [T, truth] = psyrat_sim_dod_native();
            events = truth.events;
            sdLoc = truth.sdLoc;
            cellLogResid = truth.cellLogResid;
            cvec = [1 -1 -1 1].';
            simPersonVar = var(truth.personEffects(1:4, :), 0, 2)';   % 1 x 4, realized
            simTrialVar  = var(truth.trialEffects(1:4, :), 0, 2)';    % 1 x 4, realized
            simContrastVar = var(cvec.' * truth.personEffects(1:4, :)); % c' Sigma_id c, realized

            % ---- run native HMC through the full pipeline (diffest = 3) ----
            rel = psyrat_computevarcomp( ...
                'data', T, ...
                'diffest', 3, ...
                'dodmap', events, ...
                'engine', 3, ...
                'chains', 2, ...
                'warmup', 1000, ...
                'sampling', 1000, ...
                'seed', 12345, ...
                'verbose', 1, ...
                'showgui', 1);

            testCase.verifyEqual(rel.analysis, 'ic_dodiff');
            testCase.verifyEqual(rel.engine, 'hmc');
            psyrat_test_record_native_diagnostics(testCase,rel);

            % ---- extracted draws ----
            bsig = rel.out.b_sigma{1};      % draws x 4 (b_sigma_cell)
            idvc = rel.out.id_varcov{1};    % draws x 4 x 4 (person-cell location var-cov)
            trlvc = rel.out.trl_varcov{1};  % draws x 4 x 4 (trial-cell location var-cov)
            ervar = rel.out.err_var{1};     % draws x 4 (exp(2*b_sigma_cell))
            corid = rel.out.cor_id{1};      % draws x 4 x 4
            nd = size(bsig, 1);
            testCase.verifyEqual(size(bsig), [nd 4]);
            testCase.verifyEqual(size(idvc), [nd 4 4]);

            % cor_id is a correlation block (unit diagonal) on a sample draw
            testCase.verifyEqual([corid(1,1,1) corid(1,2,2) corid(1,3,3) corid(1,4,4)], ...
                [1 1 1 1], 'AbsTol', 1e-6);

            % ---- recovery: person-cell LOCATION variances vs the SIMULATED effects ----
            for c = 1:4
                testCase.verifyEqual(mean(idvc(:, c, c)), simPersonVar(c), ...
                    'AbsTol', max(3.0, 0.5*simPersonVar(c)), ...
                    sprintf(['id_varcov(%d,%d) off (simulated %.2f, planted %.2f).'], ...
                    c, c, simPersonVar(c), sdLoc(c)^2));
            end

            % ---- recovery: per-cell residual variances. The fitted intercept takes up the
            % mean of the simulated scale effects, so the target includes these means ----
            for c = 1:4
                simLog = cellLogResid(c) + mean(truth.personEffects(4+c, :)) + ...
                    mean(truth.trialEffects(4+c, :));
                testCase.verifyEqual(mean(ervar(:, c)), exp(2*simLog), ...
                    'AbsTol', max(1.5, 0.4*exp(2*simLog)), ...
                    sprintf('err_var_Cell(%d) off (simulated %.2f, planted %.2f).', ...
                    c, exp(2*simLog), exp(2*cellLogResid(c))));
            end

            % ---- headline DoD universe-score variance c' Sigma_id c vs the simulated one ----
            uniDraws = zeros(nd, 1);
            for d = 1:nd
                Sig = squeeze(idvc(d, :, :));
                uniDraws(d) = cvec.' * Sig * cvec;
            end
            testCase.verifyEqual(mean(uniDraws), simContrastVar, ...
                'AbsTol', max(6.0, 0.4*simContrastVar));
            testCase.verifyGreaterThan(mean(uniDraws), 0);

            % ---- trial variances: printed for calibration (not asserted yet) ----
            trlHat = squeeze(mean(trlvc, 1));
            fprintf('[native DoD] trial variance hat = [%s] | simulated = [%s]\n', ...
                num2str(diag(trlHat)', '%.2f '), num2str(simTrialVar, '%.2f '));
        end
    end
end
