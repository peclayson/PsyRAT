classdef TestGammaDifftrtRegenerationMap < PsyRATTestBase
    % Are the person and occasion effects that the program of the recorded Gamma
    % 15/16 fits regenerates drawn from their exact conditional distribution?
    % Needs CmdStan.
    %
    % The program samples totals and redraws the plain effects given them.
    % TestGammaDifftrtCellCoordIdentity tests that redraw with 8,000 repeated
    % draws at a fixed state. An error smaller than the scatter of those draws
    % passes. One such error is known: the divisor sqrt(NSUB) in place of
    % sqrt(NOCC) for a participant's mean occasion interaction, when a person
    % effect correlates strongly with the log residual SD of the same person.
    %
    % This class compares on the same random numbers instead. The program also
    % saves the standard normal numbers that it draws, and the conditional mean
    % and covariance of every regenerated effect are solved from the draws
    % (PsyRATGammaDifftrtDensityReference.regeneratedMap). There is no Monte
    % Carlo error, so an error of the program is seen at every state at which it
    % changes the distribution at all. The limits are those of
    % PsyRATGammaDifftrtCellCoordChecks: Limit and Margin, in units of the
    % allowance that also applies to the conditional moments of the coefficients.
    %
    % Controls:
    %   - the wrong divisor must be seen at three states, one of them the
    %     correlated state above, and its effect on every single draw must be the
    %     one that follows from the derivation;
    %   - with as many participants as occasions the two divisors are equal: the
    %     changed text must then give the same draws and pass;
    %   - the six other wrong variants of TestGammaDifftrtCellCoordControls must
    %     be seen.

    properties
        cmdstan
        scratch
        program     % the program of the recorded fits
        model       % its build
        recorder    % the build that also saves the random numbers
        prior
    end

    methods (TestClassSetup)
        function prepare(testCase)
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan), ...
                'This class needs CmdStan and the bundled MatlabStan.');
            addpath(genpath(p.matlabstan));
            testCase.cmdstan = p.cmdstan;
            testCase.scratch = tempname; mkdir(testCase.scratch);
            testCase.addTeardown(@() rmdir(testCase.scratch, 's'));
            testCase.prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            testCase.program = PsyRATGammaDifftrtDensityReference.recordedProgram();
            [testCase.model, testCase.recorder] = testCase.buildPair(testCase.program, 'program');
        end
    end

    methods (Test)
        function testRegeneratedEffectsFollowTheirExactConditionalLaw(testCase)
            % Columns: design, moderators, sserrvar (1 = analysis 15, 2 = 16),
            % SDs and correlations of the state (empty = as a short run left it).
            [comparable, independent, correlated] = localStates();
            cases = {'one_missing', 1, 1, []; 'one_missing', 1, 1, comparable; 'one_missing', 1, 1, independent; ...
                'one_missing', 1, 1, correlated; 'two_missing', 2, 2, correlated; 'square', 1, 1, comparable};
            for k = 1:size(cases, 1)
                [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable(cases{k, 1:2}), cases{k, 3});
                report = testCase.compare(testCase.model, testCase.recorder, data, cases{k, 4}, sprintf('law_%d', k));
                localPrint(sprintf('%s, %d moderator(s), analysis %d', cases{k, 1:2}, 14 + cases{k, 3}), report);
                testCase.verifyLessThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                    sprintf('The regenerated effects do not follow their conditional distribution (%s).', report.worst));
            end
        end

        function testWrongDivisorIsSeenAtEveryState(testCase)
            variants = PsyRATGammaDifftrtCellCoordChecks.regenerationVariants();
            wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{1, 2:4});
            [wrongModel, wrongRecorder] = testCase.buildPair(wrong, 'divisor');
            [comparable, independent, correlated] = localStates();
            states = {'correlations of a short run', comparable; 'independent effects', independent; ...
                'each person effect correlated .96 with its own log SD', correlated};
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 1), 1);
            for k = 1:size(states, 1)
                right = testCase.compare(testCase.model, testCase.recorder, data, states{k, 2}, sprintf('right_%d', k));
                report = testCase.compare(wrongModel, wrongRecorder, data, states{k, 2}, sprintf('wrong_%d', k));
                localPrint(['wrong divisor, ' states{k, 1}], report);
                testCase.verifyLessThan(right.excess, PsyRATGammaDifftrtCellCoordChecks.Limit, 'The program itself must pass at this state.');
                testCase.verifyGreaterThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Margin, ...
                    sprintf('The wrong divisor was not seen (%s).', states{k, 1}));
                % The same draws of both programs differ by what the derivation gives, and nowhere else.
                testCase.verifyEqual(report.innovation, right.innovation, 'The two programs must draw the same random numbers.');
                expected = localDivisorEffect(right, 6, 3);
                testCase.verifyLessThan(max(abs(report.draws - right.draws - expected), [], 'all'), PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                    'The wrong divisor changed the draws in another way than the derivation predicts.');
                testCase.verifyGreaterThan(max(abs(expected), [], 'all'), 1e-3, 'The predicted change must be material.');
            end

            % As many participants as occasions: both divisors are the same number.
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('square', 1), 1);
            right = testCase.compare(testCase.model, testCase.recorder, data, comparable, 'right_square');
            report = testCase.compare(wrongModel, wrongRecorder, data, comparable, 'wrong_square');
            localPrint('changed divisor, three participants and three occasions', report);
            testCase.verifyLessThan(max(abs(report.draws - right.draws), [], 'all'), PsyRATGammaDifftrtCellCoordChecks.Exact, ...
                'With equal divisors the changed text must give the same draws.');
            testCase.verifyLessThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Limit, ...
                'With equal divisors the changed text must pass.');
        end

        function testOtherWrongRegenerationsAreSeen(testCase)
            variants = PsyRATGammaDifftrtCellCoordChecks.regenerationVariants();
            comparable = localStates();
            [~, data] = PsyRATGammaDifftrtDensityReference.emit(localTable('one_missing', 1), 1);
            for v = 2:size(variants, 1)
                wrong = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, testCase.program, variants{v, 2:4});
                [wrongModel, wrongRecorder] = testCase.buildPair(wrong, sprintf('variant_%d', v));
                report = testCase.compare(wrongModel, wrongRecorder, data, comparable, sprintf('variant_run_%d', v));
                localPrint(['wrong ' variants{v, 1}], report);
                testCase.verifyGreaterThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Margin, ...
                    sprintf('The comparison on the same random numbers did not detect a wrong %s.', variants{v, 1}));
            end
        end
    end

    methods
        function [plain, saving] = buildPair(testCase, code, name)
            % CODE, and the same program that also saves its random numbers.
            plain = PsyRATGammaDifftrtDensityReference.compile(code, testCase.cmdstan, fullfile(testCase.scratch, ['build_' name]));
            saving = PsyRATGammaDifftrtDensityReference.compile(PsyRATGammaDifftrtDensityReference.recordInnovations(code), ...
                testCase.cmdstan, fullfile(testCase.scratch, ['build_' name '_recorder']));
        end

        function report = compare(testCase, plain, saving, data, target, name)
            report = PsyRATGammaDifftrtDensityReference.regeneratedMap(plain, saving, data, fullfile(testCase.scratch, ['run_' name]), ...
                testCase.prior, 20261233, PsyRATGammaDifftrtCellCoordChecks.MapDraws, target);
            PsyRATGammaDifftrtCellCoordChecks.verifyMapIsExact(testCase, report);
        end
    end
end

function tbl = localTable(design, moderators)
% The designs of the density reference, and 'square': three participants and three occasions.
if strcmp(design, 'square')
    tbl = PsyRATGammaDifftrtDensityReference.designTable('complete', moderators);
    tbl = tbl(tbl.id <= 3, :);
else
    tbl = PsyRATGammaDifftrtDensityReference.designTable(design, moderators);
end
end

function [comparable, independent, correlated] = localStates()
% States with SDs of comparable size: person correlations as a short run left
% them, no person correlations, and each person effect (columns 1 and 2)
% correlated .96 with the log residual SD of the same event (columns 3 and 4).
comparable = PsyRATGammaDifftrtCellCoordChecks.comparableSds();
independent = comparable; independent.cor_id = eye(4);
correlated = comparable; correlated.cor_id = eye(4) + .96 * [zeros(2) eye(2); eye(2) zeros(2)];
end

function change = localDivisorEffect(report, nsub, nocc)
% Change of the same draws when the mean occasion interaction u of a person has
% the wrong divisor. Given the random part t of a person total, the program draws
% u = u0 + (S/nocc)*[V^-1*(t - e - u0)] with u0 = F*z/sqrt(nocc), S = F*F' and V
% the covariance of t, and the person effect is t - u. Only u0 changes, so the
% effect changes by -(I - (S/nocc)*[V^-1]) times the change of u0, where [.]
% takes the two mean columns. Nothing else changes.
F = report.h.factor.oid; S = report.h.S.oid / nocc;
V = report.h.S.id; V(1:2, 1:2) = V(1:2, 1:2) + S;
Vinv = inv(V);
gain = -(eye(2) - S * Vinv(1:2, 1:2)) * F * (1 / sqrt(nsub) - 1 / sqrt(nocc));
first = size(report.innovation, 2) - 6 * nsub - 6 * (nocc - 1);     % numbers drawn before those of person 1
change = zeros(size(report.draws));
for p = 1:nsub
    z = report.innovation(:, first + 6 * (p - 1) + (5:6));
    for e = 1:2
        change(:, strcmp(report.label, sprintf('r_id.%d.%d', p, e))) = z * gain(e, :)';
    end
end
end

function localPrint(name, report)
fprintf(['%s: %.3g of the allowance (error %.3g, %s); %d draws of %d effects; linear to %.2g, ' ...
    'both builds equal to %.2g, condition number %.2g\n'], name, report.excess, report.error, report.worst, ...
    report.ndraws, report.nquantities, report.linear, report.same, report.condition);
end
