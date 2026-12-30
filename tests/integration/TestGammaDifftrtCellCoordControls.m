classdef TestGammaDifftrtCellCoordControls < PsyRATTestBase
    % Controls for TestGammaDifftrtCellCoordIdentity: would its checks notice a
    % wrong cell-coordinate program? Needs CmdStan.
    %
    % Each variant changes ONE statement of the program of the recorded fits
    % (tests/fixtures/gamma_difftrt/cell_program.stan), compiles it, and
    % requires the check named for it to fail with the margin stated in
    % PsyRATGammaDifftrtCellCoordChecks (the limits of the identity class and
    % the margins of the controls are constants there). A variant that changes
    % generated quantities only must also leave the other checks intact by the
    % limits of the identity class, so that each check is shown to see
    % something the others do not.
    %
    % A variant that only changes the sampled coordinates (an information
    % constant, an origin) is still a correct program for the model. It is a
    % control on the reference, which must rebuild the kept coordinates with
    % the maps the program states: a program whose maps differ from those
    % stated for it fails.
    %
    % The variants of the joint log likelihood block
    % (testWrongJointLogLikelihoodIsDetected) are read by the comparison with
    % the reference and by the comparison with the likelihood term of the
    % model block; the tolerance of both is
    % PsyRATGammaDifftrtCellCoordChecks.JointRelative.
    %
    % No variant deletes the Jacobian of the per-person map. Without that term
    % the target is not integrable: its density grows without bound as the
    % person-by-occasion SDs go to zero, the sampler follows it, and the
    % reference cannot be evaluated at a numerically singular covariance
    % (observed on the prototype fixture, 2026-11-16). Counting the term twice
    % keeps the target proper.

    properties
        cmdstan
        scratch
        program    % the program of the recorded fits
        data       % one incomplete design with three occasions
    end

    methods (TestClassSetup)
        function prepare(testCase)
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan), ...
                'The controls need CmdStan and the bundled MatlabStan.');
            addpath(genpath(p.matlabstan));
            testCase.cmdstan = p.cmdstan;
            testCase.scratch = tempname; mkdir(testCase.scratch);
            testCase.addTeardown(@() rmdir(testCase.scratch, 's'));
            testCase.program = PsyRATGammaDifftrtDensityReference.recordedProgram();
            [~, testCase.data] = PsyRATGammaDifftrtDensityReference.emit( ...
                PsyRATGammaDifftrtDensityReference.designTable('one_missing', 1), 1);
        end
    end

    methods (Test)
        function testWrongDensitiesAreDetected(testCase)
            % Columns: what is wrong, the statement, its replacement, which occurrence.
            variants = { ...
                'Jacobian of the per-person map (counted twice)', ...
                    'target += cell_log_jacobian;', 'target += 2 * cell_log_jacobian;', 'only'; ...
                'information constants of the cells', ...
                    'matrix[NSUB,NOCC] info_po1 = 11 * count_po1;', 'matrix[NSUB,NOCC] info_po1 = 12 * count_po1;', 'only'; ...
                'covariance of the trial totals', ...
                    'matrix[2,2] S_trl_total=S_trl+S_to/NOCC;', 'matrix[2,2] S_trl_total=S_trl;', 'only'; ...
                'covariance of the occasion totals', ...
                    'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;', 'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB;', 'model'; ...
                'share of the occasion interaction in the person totals', ...
                    'S_person_total[1:2,1:2] += S_oid/NOCC;', 'S_person_total[1:2,1:2] += S_oid/NSUB;', 'model'; ...
                'origin of the cell coordinates', ...
                    'cell_total1[p]=mu_prior_center[1]+y[1:NOCC];', 'cell_total1[p]=mu_prior_center[1]+0.01+y[1:NOCC];', 'only'; ...
                'origin of the person log-SD totals', ...
                    'S_dev+rep_matrix(log_sigma_prior_center'',NSUB));', 'S_dev+0.01+rep_matrix(log_sigma_prior_center'',NSUB));', 'only'; ...
                'number of level means in the collapsed prior', ...
                    'for (block_index in 0:2) for (e in 1:2)', 'for (block_index in 0:1) for (e in 1:2)', 'only'; ...
                'divisor of a level mean', ...
                    'LC[(D+5):(D+6),(D+5):(D+6)] = person_trial_L/sqrt(NTID);', 'LC[(D+5):(D+6),(D+5):(D+6)] = person_trial_L/sqrt(NOCC);', 'only'; ...
                'prior mean of the collapsed coordinates', ...
                    '| A*prior_mean,qr_thin_R', '| rep_vector(0,DCOEF),qr_thin_R', 'only'; ...
                'prior of the doubly centered person-by-occasion grid', ...
                    'target += paired_normal_logdensity(H_po[,1],H_po[,2],sd_oid,L_oid);', ...
                    'target += paired_normal_logdensity(H_po[,1],H_po[,2],sd_occ,L_oid);', 'only'};
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            for v = 1:size(variants, 1)
                wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{v, 2}, variants{v, 3}, variants{v, 4});
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_density_%d', v)));
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, testCase.data, ...
                    fullfile(testCase.scratch, sprintf('run_density_%d', v)), prior, 20261231);
                fprintf('Wrong %s: density %.3g of the allowance (deviation %.3g)\n', variants{v, 1}, report.excess, report.deviation);
                testCase.verifyGreaterThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Margin, ...
                    sprintf('The density identity did not detect a wrong %s.', variants{v, 1}));
            end
        end

        function testWrongGeneratedQuantitiesAreDetected(testCase)
            % These variants change generated quantities only, so the density
            % must still agree. Last column: the check that must see the variant.
            variants = { ...
                'covariance of the trial totals in the regenerated coefficients', ...
                    'matrix[2,2] S_trl_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl))+S_to/NOCC;', ...
                    'matrix[2,2] S_trl_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl));', 'only', 'conditional'; ...
                'share of the occasion interaction in the regenerated coefficients', ...
                    'S_person_total[1:2,1:2] += S_oid/NOCC;', 'S_person_total[1:2,1:2] += S_oid/NSUB;', 'gq', 'conditional'; ...
                'prior mean in the regenerated coefficients', ...
                    'mdivide_left_tri_low(T'',to_vector(F)-A*prior_mean);', 'mdivide_left_tri_low(T'',to_vector(F));', 'only', 'conditional'; ...
                'level means in the person log-SD effects', ...
                    'v[DCOEF+2]+v[DCOEF+4]+v[DCOEF+6],0,0];', 'v[DCOEF+2]+v[DCOEF+4]+v[DCOEF+6],0.001,0];', 'only', 'recovery'; ...
                'event order of the moderator coefficients that consumers read', ...
                    'b_dim[2*j-2+e]=B[j+1,e];', 'b_dim[2*j-2+e]=B[j+1,3-e];', 'only', 'copies'};
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            for v = 1:size(variants, 1)
                wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{v, 2}, variants{v, 3}, variants{v, 4});
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_gq_%d', v)));
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, testCase.data, ...
                    fullfile(testCase.scratch, sprintf('run_gq_%d', v)), prior, 20261232);
                fprintf('Wrong %s: density %.3g of the allowance, conditional moments %.3g of the allowance, recovery %.3g, coefficient copies %.3g\n', ...
                    variants{v, 1}, report.excess, report.conditional, report.recovery, report.copies);
                testCase.verifyLessThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                    sprintf('The variant "%s" was meant to leave the density intact.', variants{v, 1}));
                switch variants{v, 5}
                    case 'conditional'
                        testCase.verifyLessThan(report.recovery, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                            sprintf('The variant "%s" was meant to pass the algebraic recovery check.', variants{v, 1}));
                        testCase.verifyGreaterThan(report.conditional, PsyRATGammaDifftrtCellCoordChecks.Margin, ...
                            sprintf('The conditional-moment check did not detect a wrong %s.', variants{v, 1}));
                        testCase.verifyEqual(report.copies, 0, ...
                            sprintf('The variant "%s" was meant to leave the coefficient copies intact.', variants{v, 1}));
                    case 'recovery'
                        testCase.verifyLessThan(report.conditional, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                            sprintf('The variant "%s" was meant to leave the conditional moments intact.', variants{v, 1}));
                        testCase.verifyGreaterThan(report.recovery, PsyRATGammaDifftrtCellCoordChecks.RecoveryControl, ...
                            sprintf('The recovery check did not detect wrong %s.', variants{v, 1}));
                        testCase.verifyEqual(report.copies, 0, ...
                            sprintf('The variant "%s" was meant to leave the coefficient copies intact.', variants{v, 1}));
                    case 'copies'
                        testCase.verifyLessThan(report.conditional, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                            sprintf('The variant "%s" was meant to leave the conditional moments intact.', variants{v, 1}));
                        testCase.verifyLessThan(report.recovery, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                            sprintf('The variant "%s" was meant to pass the algebraic recovery check.', variants{v, 1}));
                        testCase.verifyGreaterThan(report.copies, 1e-6, ...
                            sprintf('The check of the coefficient copies did not detect a wrong %s.', variants{v, 1}));
                end
            end
        end

        function testWrongRegenerationIsDetected(testCase)
            % Variants of the random part of the regenerated person and occasion
            % effects. The density, the conditional coefficient moments, the
            % algebraic recovery, the saved totals and the coefficient copies
            % must stay intact (required below for every variant); the
            % repeated-draw check must see the variant.
            %
            % Exception: the wrong divisor of the mean occasion interaction is
            % judged by the comparison on the same random numbers
            % (PsyRATGammaDifftrtDensityReference.regeneratedMap). How far this
            % variant moves the repeated-draw statistic depends on the state: by
            % about 13 to 16 standard errors in two ordinary examples, by about
            % 1.3 when each person effect correlates .96 with the log residual SD
            % of the same person. In a recorded run with CmdStan 2.36.0 it moved
            % 4.63, below the 5 required, and this test failed. That result
            % stands; the limit is unchanged and still applies to the six other
            % variants. The statistic is still computed and printed for all seven.
            % TestGammaDifftrtRegenerationMap covers more states and all variants.
            variants = PsyRATGammaDifftrtCellCoordChecks.regenerationVariants();
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            for v = 1:size(variants, 1)
                wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{v, 2}, variants{v, 3}, variants{v, 4});
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_regenerated_%d', v)));
                report = PsyRATGammaDifftrtDensityReference.regenerated(built, testCase.data, ...
                    fullfile(testCase.scratch, sprintf('run_regenerated_%d', v)), prior, 20261233, 8000, ...
                    PsyRATGammaDifftrtCellCoordChecks.comparableSds());
                fprintf('Wrong %s: means off by up to %.1f standard errors (%s), covariances by up to %.1f (%s)\n', ...
                    variants{v, 1}, report.mean_z, report.worst_mean, report.cov_z, report.worst_cov);
                switch variants{v, 5}
                    case 'repeated'
                        testCase.verifyGreaterThan(max(report.mean_z, report.cov_z), PsyRATGammaDifftrtCellCoordChecks.Regenerated, ...
                            sprintf('The repeated-draw check did not detect a wrong %s.', variants{v, 1}));
                    case 'same'
                        recorder = PsyRATGammaDifftrtDensityReference.compile( ...
                            PsyRATGammaDifftrtDensityReference.recordInnovations(wrong), testCase.cmdstan, ...
                            fullfile(testCase.scratch, sprintf('build_recorder_%d', v)));
                        exact = PsyRATGammaDifftrtDensityReference.regeneratedMap(built, recorder, testCase.data, ...
                            fullfile(testCase.scratch, sprintf('run_recorder_%d', v)), prior, 20261233, ...
                            PsyRATGammaDifftrtCellCoordChecks.MapDraws, PsyRATGammaDifftrtCellCoordChecks.comparableSds());
                        fprintf('    on the same random numbers: %.3g of the allowance (%.3g, %s)\n', exact.excess, exact.error, exact.worst);
                        PsyRATGammaDifftrtCellCoordChecks.verifyMapIsExact(testCase, exact);
                        testCase.verifyGreaterThan(exact.excess, PsyRATGammaDifftrtCellCoordChecks.Margin, ...
                            sprintf('The comparison on the same random numbers did not detect a wrong %s.', variants{v, 1}));
                    otherwise
                        testCase.assertFail(sprintf('Unknown check "%s".', variants{v, 5}));
                end
                testCase.verifyLessThan(report.state, 1e-8, 'The sampled coordinates moved between the repeated draws.');
                % The other checks are blind to this variant.
                other = PsyRATGammaDifftrtDensityReference.evaluate(built, testCase.data, ...
                    fullfile(testCase.scratch, sprintf('run_regenerated_other_%d', v)), prior, 20261234);
                testCase.verifyLessThan(other.excess, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                    sprintf('The variant "%s" was meant to leave the density intact.', variants{v, 1}));
                testCase.verifyLessThan(other.conditional, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                    sprintf('The variant "%s" was meant to leave the conditional moments intact.', variants{v, 1}));
                testCase.verifyLessThan(other.recovery, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                    sprintf('The variant "%s" was meant to pass the algebraic recovery check.', variants{v, 1}));
                testCase.verifyLessThan(other.saved, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                    sprintf('The variant "%s" was meant to leave the saved totals intact.', variants{v, 1}));
                testCase.verifyEqual(other.copies, 0, ...
                    sprintf('The variant "%s" was meant to leave the coefficient copies intact.', variants{v, 1}));
            end
        end

        function testWrongJointLogLikelihoodIsDetected(testCase)
            % Variants of the joint log likelihood block in generated
            % quantities. The model block is untouched, so the density
            % identity and the other checks must stay intact; the two checks
            % of the saved joint log likelihood (against the reference, and
            % against the likelihood term of the model block) must see the
            % variant with the margin PsyRATGammaDifftrtCellCoordChecks.Margin.
            % Last column: what must fail.
            %   'event'  the rows are assigned to the wrong event. The two event
            %            sums swap and their sum, the total, is the same number
            %            (addition is commutative in floating point), so the
            %            total check must PASS and only the per-event check may
            %            see it. This shows that the per-event check is needed.
            %   'total'  a term of the rebuilt predictor is missing, so every
            %            row's mean, and with it the total and both events, is
            %            wrong while the sampled density is not.
            variants = { ...
                'event indicator of the joint log likelihood', ...
                    'int row_event = meas1[n] == 1 ? 1 : 2;', 'int row_event = meas2[n] == 1 ? 1 : 2;', 'only', 'event'; ...
                'person-by-trial term of the predictor rebuilt for the joint log likelihood', ...
                    'mu += d_tid[TID, 1] .* meas1 + d_tid[TID, 2] .* meas2;', ...
                    '// person-by-trial term dropped for the control', 'gq', 'total'};
            limit = PsyRATGammaDifftrtCellCoordChecks.Limit; margin = PsyRATGammaDifftrtCellCoordChecks.Margin;
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            % The programs without the likelihood statement and restricted to
            % one event are built from the CORRECT program. They serve the
            % variants because a variant changes generated quantities only
            % (asserted below), and log_prob does not run generated quantities.
            texts = PsyRATGammaDifftrtCellCoordChecks.likelihoodVariants(testCase, testCase.program);
            reduced = struct();
            for field = {'none', 'event1', 'event2'}
                reduced.(field{1}) = PsyRATGammaDifftrtDensityReference.compile(texts.(field{1}), testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_joint_%s', field{1})));
            end
            gq = strfind(testCase.program, 'generated quantities {');
            testCase.assertNumElements(gq, 1);
            for v = 1:size(variants, 1)
                wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{v, 2}, variants{v, 3}, variants{v, 4});
                testCase.assertEqual(wrong(1:gq), testCase.program(1:gq), ...
                    sprintf('The variant "%s" must change generated quantities only.', variants{v, 1}));
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_joint_variant_%d', v)));
                workdir = fullfile(testCase.scratch, sprintf('run_joint_%d', v));
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, testCase.data, workdir, prior, 20261235);
                block = PsyRATGammaDifftrtDensityReference.modelBlockLikelihood(workdir, reduced);
                [refTotal, refEvent] = PsyRATGammaDifftrtCellCoordChecks.referenceJointExcess(report);
                [modTotal, modEvent, split] = PsyRATGammaDifftrtCellCoordChecks.modelJointExcess(block);
                fprintf(['Wrong %s: density %.3g of the allowance; joint log likelihood against the reference: total %.3g, ' ...
                    'events %.3g of the allowance (largest errors %.3g and %.3g); against the model block: total %.3g, ' ...
                    'events %.3g of the allowance (largest errors %.3g and %.3g); event split %.3g\n'], ...
                    variants{v, 1}, report.excess, refTotal, refEvent, report.joint_total, report.joint_event, ...
                    modTotal, modEvent, max(block.error(:, 1)), max(block.error(:, 2:3), [], 'all'), split);
                % A control must be detected by a wrong finite value, not by a
                % non-finite one (an Inf error would also clear the margin).
                testCase.verifyTrue(report.has_joint, 'The variant does not save the joint log likelihood.');
                testCase.verifyEmpty(report.joint_nonfinite, sprintf('Non-finite joint values (reference comparison) at draw rows %s.', ...
                    mat2str(report.joint_nonfinite(:)')));
                testCase.verifyEmpty(block.nonfinite, sprintf('Non-finite joint values or log densities at draw rows %s.', ...
                    mat2str(block.nonfinite(:)')));
                % The other checks are blind to this variant.
                testCase.verifyLessThan(report.excess, limit, sprintf('The variant "%s" was meant to leave the density intact.', variants{v, 1}));
                testCase.verifyLessThan(report.conditional, limit, sprintf('The variant "%s" was meant to leave the conditional moments intact.', variants{v, 1}));
                testCase.verifyLessThan(report.recovery, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                    sprintf('The variant "%s" was meant to pass the algebraic recovery check.', variants{v, 1}));
                testCase.verifyLessThan(report.saved, PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                    sprintf('The variant "%s" was meant to leave the saved totals intact.', variants{v, 1}));
                testCase.verifyEqual(report.copies, 0, sprintf('The variant "%s" was meant to leave the coefficient copies intact.', variants{v, 1}));
                % Both variants still form the total as the sum of the events,
                % and the reduced programs still split the model block's
                % likelihood correctly: the failures below are the variant's.
                testCase.verifyEqual(report.joint_exact, 0, sprintf('The variant "%s" was meant to keep the total the sum of the events.', variants{v, 1}));
                testCase.verifyEqual(block.exact, 0, sprintf('The variant "%s" was meant to keep the total the sum of the events.', variants{v, 1}));
                testCase.verifyLessThan(split, limit, 'The reduced programs do not split the likelihood of the model block by event.');
                switch variants{v, 5}
                    case 'event'
                        testCase.verifyLessThan(refTotal, limit, sprintf('The variant "%s" was meant to leave the total intact (reference).', variants{v, 1}));
                        testCase.verifyLessThan(modTotal, limit, sprintf('The variant "%s" was meant to leave the total intact (model block).', variants{v, 1}));
                        testCase.verifyGreaterThan(refEvent, margin, sprintf('The per-event check against the reference did not detect a wrong %s.', variants{v, 1}));
                        testCase.verifyGreaterThan(modEvent, margin, sprintf('The per-event check against the model block did not detect a wrong %s.', variants{v, 1}));
                    case 'total'
                        testCase.verifyGreaterThan(refTotal, margin, sprintf('The total check against the reference did not detect a wrong %s.', variants{v, 1}));
                        testCase.verifyGreaterThan(refEvent, margin, sprintf('The per-event check against the reference did not detect a wrong %s.', variants{v, 1}));
                        testCase.verifyGreaterThan(modTotal, margin, sprintf('The total check against the model block did not detect a wrong %s.', variants{v, 1}));
                        testCase.verifyGreaterThan(modEvent, margin, sprintf('The per-event check against the model block did not detect a wrong %s.', variants{v, 1}));
                end
            end
        end
    end
end
