classdef TestGammaDynamicTwoFacetDensityIdentity < PsyRATTestBase
    % Density identity for the programs from which the program of the recorded
    % Gamma location-scale two-facet dynamic difference fits (analyses 15 and 16)
    % descends, each kept as a fixture:
    %   - the collapsed program, the text from which it was made
    %     (tests/fixtures/gamma_difftrt/collapsed_program.stan;
    %     TestGammaDynamicTwoFacetPrior ties it to the stage-5 program);
    %   - the stage-5 program that produced the archived fits;
    %   - the cell-coordinate prototype whose fits were compared with them.
    % The program of the recorded fits itself is the subject of
    % TestGammaDifftrtCellCoordIdentity and TestGammaDifftrtCellCoordControls,
    % and the program that is fitted now of the checks in tests/fixtures/gamma_trt.
    %
    % A program text is built with CmdStan, the Stan data are taken from
    % production through the snapshot hook (no fit is launched), and CmdStan's
    % own log density is compared with an independent dense reference of the
    % plain model (PsyRATGammaDifftrtDensityReference). The difference must be
    % the same constant at every draw. Deliberately wrong variants must fail,
    % which shows that the check can fail.
    %
    % The intercept prior centers are data (owner ruling R2). The reference reads
    % them from the data file CmdStan reads; the tests state independently what
    % those values must be (the log of each event's sample mean, and that plus
    % 0.5*log(2/18)).

    properties
        cmdstan
        model      % the collapsed program, built once per class
        code       % its text, from the fixture
        scratch
    end

    properties (TestParameter)
        Design = {'complete', 'one_missing', 'holes'};
    end

    methods (TestClassSetup)
        function buildOnce(testCase)
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan), ...
                'The density identity needs CmdStan and the bundled MatlabStan.');
            addpath(genpath(p.matlabstan));
            testCase.cmdstan = p.cmdstan;
            testCase.scratch = tempname; mkdir(testCase.scratch);
            testCase.addTeardown(@() rmdir(testCase.scratch, 's'));
            testCase.code = fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_difftrt', 'collapsed_program.stan'));
            testCase.model = PsyRATGammaDifftrtDensityReference.compile( ...
                testCase.code, testCase.cmdstan, fullfile(testCase.scratch, 'build'));
        end
    end

    methods (Test)
        function testCollapsedProgramMatchesDenseReference(testCase, Design)
            % Data of analysis 15, one moderator, three designs.
            tbl = localTable(Design, 1);
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(tbl, 1);
            report = PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, data, ...
                fullfile(testCase.scratch, ['run15_' Design]), PsyRATGammaDifftrtDensityReference.defaultPrior(), 20261116);
            localVerifyIdentity(testCase, report);
            testCase.verifyEqual(report.center, localExpectedCenters(tbl), 'AbsTol', 2e-6, ...
                'The intercept prior centers are not the data-derived values.');
        end

        function testCollapsedProgramWithTwoModeratorsMatchesDenseReference(testCase)
            % Data of analysis 16; two moderators give six design columns.
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 2), 2);
            testCase.assertEqual(data.KDIM, 6);
            report = PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, data, ...
                fullfile(testCase.scratch, 'run16_two_moderators'), PsyRATGammaDifftrtDensityReference.defaultPrior(), 20261117);
            localVerifyIdentity(testCase, report);
        end

        function testStageFiveProgramMatchesTheReferenceUnderItsOwnPrior(testCase)
            % The archived program of the stage-5 evidence, kept as a fixture,
            % is evaluated against the same reference with the prior it was
            % fitted under. This ties later programs to the archived fits.
            fixture = fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_difftrt', 'stage5_program.stan'));
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 1), 1);
            built = PsyRATGammaDifftrtDensityReference.compile(fixture, testCase.cmdstan, fullfile(testCase.scratch, 'build_stage5'));
            report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                fullfile(testCase.scratch, 'run_stage5'), PsyRATGammaDifftrtDensityReference.stageFivePrior(), 20261119);
            localVerifyIdentity(testCase, report);
        end

        function testCellPrototypeMatchesDenseReference(testCase)
            % The cell-coordinate prototype (variant g), kept as a fixture, is
            % the program whose fits were compared with the archived ones before
            % the port into the builder. The reference in cell-coordinate mode
            % must reproduce its log density under the prior that prototype
            % states (the stage-5 prior with fixed centers) and with its origins
            % (computed from the scores). The reference rebuilds the kept
            % coordinates from the SAMPLED ones, so this also checks the
            % per-person map and the partial noncentering of the trial side.
            % The prototype reports no conditional coefficient moments; that
            % check comes with the port.
            fixture = fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_difftrt', 'cell_prototype_g.stan'));
            built = PsyRATGammaDifftrtDensityReference.compile(fixture, testCase.cmdstan, fullfile(testCase.scratch, 'build_cell_prototype'));
            prior = PsyRATGammaDifftrtDensityReference.cellPrototypePrior();
            cases = {'one_missing', 1, 1, 20261121; 'holes', 1, 1, 20261122; 'one_missing', 2, 2, 20261123};
            for k = 1:size(cases, 1)
                [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable(cases{k, 1}, cases{k, 2}), cases{k, 3});
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                    fullfile(testCase.scratch, sprintf('run_cell_prototype_%d', k)), prior, cases{k, 4});
                fprintf('Cell prototype, design %s, %d moderator(s): ', cases{k, 1}, cases{k, 2});
                localVerifyCellIdentity(testCase, report);
            end
        end

        function testWrongCellPrototypesAreDetected(testCase)
            % Each variant changes one line of the prototype; the identity in
            % cell-coordinate mode must see every one of them.
            %
            % The Jacobian variant counts the term twice instead of deleting
            % it. Without the term the target is not integrable: its density
            % grows without bound as the person-by-occasion SDs go to zero, the
            % sampler follows it (sd_oid near 2e-8 within 190 iterations when
            % this was tried on 2026-11-16), and the reference cannot be
            % evaluated at a numerically singular covariance. Counted twice,
            % the extra factor is bounded near zero and the target stays proper.
            fixture = fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_difftrt', 'cell_prototype_g.stan'));
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 1), 1);
            prior = PsyRATGammaDifftrtDensityReference.cellPrototypePrior();
            variants = { ...
                'Jacobian of the per-person map (counted twice)', 'target += block_log_jacobian;', 'target += 2 * block_log_jacobian;'; ...
                'information constants of the cells', 'matrix[NSUB,NOCC] info_po1 = 11 * count_po1;', 'matrix[NSUB,NOCC] info_po1 = 12 * count_po1;'; ...
                'covariance of the trial totals', 'matrix[2,2] S_trl_total=S_trl+S_to/NOCC;', 'matrix[2,2] S_trl_total=S_trl;'; ...
                'covariance of the occasion totals', 'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;', 'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB;'; ...
                'share of the occasion interaction in the person totals', 'S_person_total[1:2,1:2] += S_oid/NOCC;', 'S_person_total[1:2,1:2] += S_oid/NSUB;'; ...
                'origin of the cell coordinates', 'Y1[p]=mu_offset[1]+y[1:NOCC];', 'Y1[p]=mu_offset[1]+0.01+y[1:NOCC];'};
            for v = 1:size(variants, 1)
                testCase.assertEqual(numel(strfind(fixture, variants{v, 2})), 1, ...
                    sprintf('The anchor for the variant "%s" must occur exactly once in the prototype.', variants{v, 1}));
                wrong = strrep(fixture, variants{v, 2}, variants{v, 3});
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_wrong_cell_%d', v)));
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                    fullfile(testCase.scratch, sprintf('run_wrong_cell_%d', v)), prior, 20261124);
                fprintf('Wrong %s: density %.3g of the allowance (deviation %.3g)\n', variants{v, 1}, report.excess, report.deviation);
                testCase.verifyGreaterThan(report.excess, 10, ...
                    sprintf('The identity in cell-coordinate mode did not detect a wrong %s.', variants{v, 1}));
            end
        end

        function testWrongCollapsedProgramsAreDetected(testCase)
            % Each variant changes one thing, and the check named in its last
            % column must see it. Variants marked 'last' change only the final
            % occurrence of the anchor, which lies in generated quantities.
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 1), 1);
            variants = { ...
                'grand-mean divisor of one block', '/sqrt(NOID);', '/sqrt(NSUB);', 'all', 'density'; ...
                'prior scale of one SD block', 'sd_occ ~ normal(0, 0.15);', 'sd_occ ~ normal(0, 0.25);', 'all', 'density'; ...
                'log-mean intercept prior center', 'prior_mean[first]=mu_prior_center[e];', 'prior_mean[first]=mu_prior_center[e]+0.2;', 'all', 'density'; ...
                'log-mean intercept prior center by 1e-5', 'prior_mean[first]=mu_prior_center[e];', 'prior_mean[first]=mu_prior_center[e]+1e-5;', 'all', 'density'; ...
                'log-SD intercept prior center', 'prior_mean[first]=log_sigma_prior_center[e-2];', 'prior_mean[first]=mu_prior_center[e-2];', 'all', 'density'; ...
                'coordinate origin of the person coefficients', 'total_person=U*(F+F_center)+d_id;', 'total_person=U*(F+2*F_center)+d_id;', 'all', 'density'; ...
                'prior mean of the coefficient coordinates', '| rep_vector(0,DCOEF),qr_thin_R', '| A*prior_mean,qr_thin_R', 'all', 'density'; ...
                'regenerated coefficients', 'mdivide_left_tri_low(T'',to_vector(F));', 'mdivide_left_tri_low(T'',to_vector(F)-A*prior_mean);', 'all', 'recovery'; ...
                'divisor in the regenerated coefficient moments', '/sqrt(NOID);', '/sqrt(NSUB);', 'last', 'conditional'};
            for v = 1:size(variants, 1)
                at = strfind(testCase.code, variants{v, 2});
                testCase.assertGreaterThanOrEqual(numel(at), 1, ...
                    sprintf('Anchor for the variant "%s" is missing from the program.', variants{v, 1}));
                if strcmp(variants{v, 4}, 'last')
                    testCase.assertGreaterThan(at(end), strfind(testCase.code, 'generated quantities {'), ...
                        'The last occurrence of the anchor is expected in generated quantities.');
                    wrong = [testCase.code(1:at(end) - 1) variants{v, 3} testCase.code(at(end) + numel(variants{v, 2}):end)];
                else
                    wrong = strrep(testCase.code, variants{v, 2}, variants{v, 3});
                end
                built = PsyRATGammaDifftrtDensityReference.compile(wrong, testCase.cmdstan, ...
                    fullfile(testCase.scratch, sprintf('build_wrong_%d', v)));
                report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                    fullfile(testCase.scratch, sprintf('run_wrong_%d', v)), PsyRATGammaDifftrtDensityReference.defaultPrior(), 20261118);
                fprintf('Wrong %s: density %.3g of the allowance (deviation %.3g), recovery error %.3g, conditional moments %.3g of the allowance\n', ...
                    variants{v, 1}, report.excess, report.deviation, report.recovery, report.conditional);
                switch variants{v, 5}
                    case 'density'
                        testCase.verifyGreaterThan(report.excess, 10, ...
                            sprintf('The identity did not detect a wrong %s.', variants{v, 1}));
                    case 'recovery'
                        testCase.verifyLessThan(report.excess, 1, ...
                            sprintf('The variant "%s" was meant to leave the density intact.', variants{v, 1}));
                        testCase.verifyGreaterThan(report.recovery, 1e-4, ...
                            sprintf('The recovery check did not detect wrong %s.', variants{v, 1}));
                    case 'conditional'
                        testCase.verifyLessThan(report.excess, 1, ...
                            sprintf('The variant "%s" was meant to leave the density intact.', variants{v, 1}));
                        testCase.verifyLessThan(report.recovery, 1e-9, ...
                            sprintf('The variant "%s" was meant to pass the algebraic recovery check.', variants{v, 1}));
                        testCase.verifyGreaterThan(report.conditional, 10, ...
                            sprintf('The conditional-moment check did not detect a wrong %s.', variants{v, 1}));
                end
            end
        end
    end
end

function localVerifyIdentity(testCase, report)
fprintf('Density identity: deviation %.3g (%.3g of the allowance) over %d draws, %d coordinates, log-density range %.1f\n', ...
    report.deviation, report.excess, report.ndraws, report.ncoordinates, report.lp_range);
% The allowance at a draw is 1e-9 + 1e-14 * cond of the reference covariance
% (see the reference class); most draws must be well conditioned, so that
% the allowance there is close to 1e-9.
testCase.verifyLessThan(report.excess, 1, 'The log density differs from the dense reference by more than a constant.');
testCase.verifyGreaterThanOrEqual(nnz(report.condition < 1e6), 30, 'Too few well-conditioned draws to test the identity sharply.');
% The draws must exercise the identity: the log density and the SDs have to vary.
testCase.verifyGreaterThan(report.lp_range, 10, 'The draws do not span enough of the log density.');
testCase.verifyTrue(all(report.sd_range(2, :) > 3 * report.sd_range(1, :)), 'An SD block barely varies across the draws.');
testCase.verifyGreaterThanOrEqual(report.ndraws, 40);
% Regenerated plain effects must reproduce the sampled coordinates exactly.
fprintf('Recovery of regenerated effects: largest error %.3g\n', report.recovery);
testCase.verifyLessThan(report.recovery, 1e-9, 'Regenerated effects do not reproduce the sampled coordinates.');
% The reported conditional coefficient moments must agree with dense conditioning.
fprintf('Conditional coefficient moments: largest error %.3g (%.3g of the allowance)\n', report.conditional_error, report.conditional);
testCase.verifyLessThan(report.conditional, 1, 'The reported conditional coefficient moments differ from dense Gaussian conditioning.');
end

function localVerifyCellIdentity(testCase, report)
fprintf('deviation %.3g (%.3g of the allowance) over %d draws, %d coordinates, log-density range %.1f, recovery error %.3g\n', ...
    report.deviation, report.excess, report.ndraws, report.ncoordinates, report.lp_range, report.recovery);
testCase.verifyLessThan(report.excess, 1, 'The log density differs from the dense reference by more than a constant.');
testCase.verifyGreaterThanOrEqual(nnz(report.condition < 1e6), 30, 'Too few well-conditioned draws to test the identity sharply.');
testCase.verifyGreaterThan(report.lp_range, 10, 'The draws do not span enough of the log density.');
testCase.verifyTrue(all(report.sd_range(2, :) > 3 * report.sd_range(1, :)), 'An SD block barely varies across the draws.');
testCase.verifyGreaterThanOrEqual(report.ndraws, 40);
% The regenerated person log residual-SD effects must reproduce the sampled totals.
testCase.verifyLessThan(report.recovery, 1e-9, 'The regenerated person log-SD effects do not reproduce the sampled totals.');
end

function center = localExpectedCenters(tbl)
% Log of each event's sample mean, and that plus 0.5*log(2/18), stated here
% independently of the production helper.
isA = strcmp(tbl.event, 'A');
logmean = [log(mean(tbl.meas(isA))) log(mean(tbl.meas(~isA)))];
center = [logmean, logmean + 0.5 * log(2 / 18)];
end

function tbl = localTable(design, nmod)
% Small unbalanced table: 6 participants, 3 occasions, up to 5 trials, unequal counts
% between events and cells. Whole participant-by-occasion cells are dropped for the
% incomplete designs (both events together, as the production guards require).
stream = RandStream('mt19937ar', 'Seed', 20261116);
nsub = 6; nocc = 3;
keep = true(nsub, nocc);
switch design
    case 'complete'
    case 'one_missing', keep(2, 3) = false;
    case 'holes',       keep(1, 2:3) = false; keep(4, 1) = false; keep(2, 3) = false;
    otherwise, error('Unknown design %s.', design);
end
id = []; event = {}; time = {}; meas = []; dim1 = []; dim2 = [];
z1 = linspace(-1, 1, nsub); z2 = cos(1:nsub);
for p = 1:nsub
    for o = 1:nocc
        if ~keep(p, o), continue; end
        for e = 1:2
            n = 2 + mod(p + o + e, 3) + (e == 2);          % 2 to 5 trials, more in event 2
            if strcmp(design, 'holes') && o == 3, n = min(n, 3); end
            for k = 1:n
                id(end+1, 1) = p; event{end+1, 1} = char('A' + e - 1); time{end+1, 1} = sprintf('O%d', o); %#ok<AGROW>
                meas(end+1, 1) = 4 * exp(0.1 * p - 0.05 * o + 0.2 * e) * (-log(rand(stream)) - log(rand(stream))) / 2; %#ok<AGROW>
                dim1(end+1, 1) = z1(p); dim2(end+1, 1) = z2(p); %#ok<AGROW>
            end
        end
    end
end
tbl = table(id, event, time, meas, dim1);
if nmod == 2, tbl.dim2 = dim2; end
end
