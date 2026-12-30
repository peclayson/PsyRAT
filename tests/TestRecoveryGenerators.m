classdef TestRecoveryGenerators < PsyRATTestBase
    % G222: the recovery generators of analyses 9 and 11 (groups) must draw ONE set of trial
    % effects for all participants, because the fitted models have one set. No fit runs here.
    % Each test (1) checks that the generator stores a single set, (2) rebuilds every score
    % from the stored effects, (3) checks that the trial means vary across trials by about
    % the planted trial variance, and (4) shows that the check can fail: the legacy generator
    % (a set per participant) gives trial means that hardly vary.
    methods (Test)
        function testDodGeneratorDrawsTrialEffectsOnce(testCase)
            nsub = 30; ntrl = 8;
            [T, truth] = psyrat_sim_dod_native();
            testCase.verifyEqual(height(T), nsub * 4 * ntrl);
            testCase.verifyEqual(size(truth.trialEffects), [8 ntrl], ...
                'The generator must hold one 8 x ntrl set of trial effects.');
            % every score is rebuilt from the stored effects
            aP = truth.personEffects; aT = truth.trialEffects;
            cm = truth.cellMu(:); cl = truth.cellLogResid(:);
            ip = @(rows) sub2ind(size(aP), rows, truth.pidx);
            it = @(rows) sub2ind(size(aT), rows, truth.tidx);
            mu  = cm(truth.eidx) + aP(ip(truth.eidx)) + aT(it(truth.eidx));
            lsg = cl(truth.eidx) + aP(ip(4 + truth.eidx)) + aT(it(4 + truth.eidx));
            testCase.verifyEqual(T.meas, mu + exp(lsg) .* truth.z, 'AbsTol', 1e-10);
            % variance of the trial means, summed over the four events
            tm = accumarray([truth.eidx truth.tidx], T.meas, [4 ntrl], @mean);
            trialMeanVar = sum(var(tm, 0, 2));
            simTrialVar = sum(var(aT(1:4, :), 0, 2));   % realized trial-effect variance
            testCase.verifyGreaterThan(trialMeanVar, 0.5 * simTrialVar, sprintf( ...
                'Trial means vary by %.2f; the simulated trial effects vary by %.2f.', ...
                trialMeanVar, simTrialVar));
            % control: the legacy generator (new trial effects per participant)
            [Tl, tl] = psyrat_sim_dod_native('TrialEffectsPerParticipant', true);
            testCase.verifyEqual(size(tl.trialEffects), [8 ntrl nsub]);
            ml = accumarray([tl.eidx tl.tidx], Tl.meas, [4 ntrl], @mean);
            testCase.verifyLessThan(sum(var(ml, 0, 2)), 0.5 * sum(tl.sdTl.^2), ...
                'The control did not reproduce the legacy defect, so this check cannot fail.');
        end

        function testMultiGroupGeneratorDrawsTrialEffectsOnce(testCase)
            nsub = 80; ntrl = 30;
            [T, truth] = psyrat_sim_dynrel_multigroup();
            testCase.verifyEqual(height(T), nsub * ntrl);
            testCase.verifyEqual(size(truth.trialEffects), [ntrl 1], ...
                'The generator must hold one ntrl x 1 vector of trial effects.');
            zs = truth.zsub(truth.sidx); np = truth.nu_p(truth.sidx);
            dp = truth.del_p(truth.sidx); bt = truth.trialEffects(truth.tidx);
            mu = truth.grand + truth.bMean * zs + np + bt;
            sg = exp(truth.sigLog0 + truth.bSigma * zs + dp);
            testCase.verifyEqual(T.meas, mu + sg .* truth.z, 'AbsTol', 1e-10);
            tm = accumarray(truth.tidx, T.meas, [ntrl 1], @mean);
            testCase.verifyGreaterThan(var(tm), 0.5 * var(truth.trialEffects), sprintf( ...
                'Trial means vary by %.2f; the simulated trial effects vary by %.2f.', ...
                var(tm), var(truth.trialEffects)));
            % control: the legacy generator
            [Tl, tl] = psyrat_sim_dynrel_multigroup('TrialEffectsPerParticipant', true);
            testCase.verifyEqual(size(tl.trialEffects), [ntrl nsub]);
            ml = accumarray(tl.tidx, Tl.meas, [ntrl 1], @mean);
            testCase.verifyLessThan(var(ml), 0.5 * tl.sigI^2, ...
                'The control did not reproduce the legacy defect, so this check cannot fail.');
        end
    end
end
