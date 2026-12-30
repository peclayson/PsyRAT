classdef TestGammaDifftrtCenters < PsyRATTestBase
    % Data-derived intercept prior centers of the Gamma two-facet dynamic
    % difference designs (analyses 15/16; owner ruling R2, 2026-11-16).
    %
    % The helper returns, for each event, the log of the event's sample mean
    % (center of the log-mean intercept prior) and that value plus
    % 0.5*(log(2) - priors.gamma.nu_center) (center of the log residual-SD
    % intercept prior). Expected values are computed here from the scores,
    % independently of the helper.
    methods (Test)
        function testCentersAreLogEventMeansAndTheReferenceDispersionRule(testCase)
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            c = psyrat_gamma_difftrt_centers(meas, a, b, gp);
            expectedMu = [log(mean(meas(a))); log(mean(meas(b)))];
            testCase.verifySize(c.mu, [2 1]);
            testCase.verifySize(c.log_sigma, [2 1]);
            % Seven significant digits, as the data writer transmits them.
            testCase.verifyEqual(c.mu, expectedMu, 'RelTol', 1e-6);
            testCase.verifyEqual(c.log_sigma, expectedMu + 0.5 * log(2 / 18), 'AbsTol', 2e-6);
            testCase.verifyNotEqual(c.mu(1), c.mu(2));
        end

        function testCentersEqualWhatTheDumpWriterTransmits(testCase)
            % The stored value must be the value CmdStan receives. The bundled
            % writer prints non-integer doubles with seven significant digits.
            addpath(fullfile(testCase.projectRoot(), 'bundled_dependents', 'MatlabStan-2.15.1.0'));
            [meas, a, b] = localScores();
            c = psyrat_gamma_difftrt_centers(meas, a, b, psyrat_default_priors().gamma);
            file = [tempname '.R']; cleanup = onCleanup(@() localDelete(file)); %#ok<NASGU>
            mstan.rdump(file, struct('mu_prior_center', c.mu, 'log_sigma_prior_center', c.log_sigma));
            txt = fileread(file);
            for name = {'mu_prior_center', 'log_sigma_prior_center'}
                tok = regexp(txt, ['(?m)^' name{1} ' <- c\(([^)]*)\)$'], 'tokens', 'once');
                testCase.assertNotEmpty(tok, sprintf('The dump has no vector %s.', name{1}));
                back = sscanf(strrep(tok{1}, ',', ' '), '%f');
                field = strrep(name{1}, '_prior_center', '');
                testCase.verifyEqual(back, c.(field), sprintf('%s changes in transport.', name{1}));
            end
        end

        function testRescalingTheScoresShiftsBothCentersByTheLogFactor(testCase)
            % The purpose of the ruling: the prior follows the measurement units.
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            base = psyrat_gamma_difftrt_centers(meas, a, b, gp);
            for factor = [1e-12 1e3]
                c = psyrat_gamma_difftrt_centers(factor * meas, a, b, gp);
                testCase.verifyEqual(c.mu - base.mu, log(factor) * [1; 1], 'AbsTol', 1e-5);
                testCase.verifyEqual(c.log_sigma - base.log_sigma, log(factor) * [1; 1], 'AbsTol', 1e-5);
            end
        end

        function testDispersionCenterFollowsNuCenter(testCase)
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            base = psyrat_gamma_difftrt_centers(meas, a, b, gp);
            gp.nu_center = log(8);
            c = psyrat_gamma_difftrt_centers(meas, a, b, gp);
            testCase.verifyEqual(c.mu, base.mu);
            testCase.verifyEqual(c.log_sigma - c.mu, 0.5 * log(2 / 8) * [1; 1], 'AbsTol', 2e-6);
        end

        function testEachCallUsesOnlyItsOwnRows(testCase)
            % Strata are fitted separately, each with its own centers.
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            first = psyrat_gamma_difftrt_centers(meas, a, b, gp);
            second = psyrat_gamma_difftrt_centers(5 * meas, a, b, gp);
            testCase.verifyEqual(second.mu - first.mu, log(5) * [1; 1], 'AbsTol', 1e-5);
            % Rows of neither event do not enter.
            extra = [meas; 1e6]; a2 = [a; false]; b2 = [b; false];
            testCase.verifyEqual(psyrat_gamma_difftrt_centers(extra, a2, b2, gp), first);
        end

        function testInvalidScoresOrIndicatorsAreRefused(testCase)
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            bad = meas; bad(find(a, 1)) = 0;
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(bad, a, b, gp), 'varargin:gammaDiffTrtCenter');
            bad = meas; bad(find(b, 1)) = -1;
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(bad, a, b, gp), 'varargin:gammaDiffTrtCenter');
            bad = meas; bad(find(b, 1)) = NaN;
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(bad, a, b, gp), 'varargin:gammaDiffTrtCenter');
            bad = meas; bad(find(a, 1)) = Inf;
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(bad, a, b, gp), 'varargin:gammaDiffTrtCenter');
            % An event without rows, indicators of the wrong length, overlapping events.
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas, a, false(size(b)), gp), 'varargin:gammaDiffTrtCenter');
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas, a(1:end-1), b, gp), 'varargin:gammaDiffTrtCenter');
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas, a, a, gp), 'varargin:gammaDiffTrtCenter');
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas * 1i, a, b, gp), 'varargin:gammaDiffTrtCenter');
            for value = {NaN, Inf, [1 2], 'x', []}
                p = gp; p.nu_center = value{1};
                testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas, a, b, p), 'varargin:gammaDiffTrtCenter');
            end
            testCase.verifyError(@() psyrat_gamma_difftrt_centers(meas, a, b, rmfield(gp, 'nu_center')), 'varargin:gammaDiffTrtCenter');
        end

        function testCustomFixedCentersAreIgnoredWithAWarning(testCase)
            % priors.gamma.mu_center and sigma_center belong to analyses 1 to 14, 17, 18
            % and 25 to 27. Analyses 15/16 do not read them; a changed value must
            % not pass silently.
            [meas, a, b] = localScores();
            gp = psyrat_default_priors().gamma;
            base = testCase.verifyWarningFree(@() psyrat_gamma_difftrt_centers(meas, a, b, gp));
            custom = gp; custom.mu_center = 1.25;
            c = testCase.verifyWarning(@() psyrat_gamma_difftrt_centers(meas, a, b, custom), ...
                'psyrat:gammaDiffTrtCentersIgnored');
            testCase.verifyEqual(c, base);
            custom = gp; custom.sigma_center = -0.625;
            c = testCase.verifyWarning(@() psyrat_gamma_difftrt_centers(meas, a, b, custom), ...
                'psyrat:gammaDiffTrtCentersIgnored');
            testCase.verifyEqual(c, base);
        end

        function testOneWarningNamesEveryChangedField(testCase)
            [meas, a, b] = localScores();
            custom = psyrat_default_priors().gamma;
            custom.mu_center = NaN; custom.sigma_center = 'text';
            % lastwarn records a warning even while its display is off.
            state = warning('off', 'psyrat:gammaDiffTrtCentersIgnored');
            restore = onCleanup(@() warning(state)); %#ok<NASGU>
            lastwarn('');
            psyrat_gamma_difftrt_centers(meas, a, b, custom);
            [message, identifier] = lastwarn;
            testCase.verifyEqual(identifier, 'psyrat:gammaDiffTrtCentersIgnored');
            testCase.verifySubstring(message, 'priors.gamma.mu_center');
            testCase.verifySubstring(message, 'priors.gamma.sigma_center');
        end
    end
end

function [meas, a, b] = localScores()
% Two events with different means and unequal row counts; positive scores.
stream = RandStream('mt19937ar', 'Seed', 20261116);
n1 = 37; n2 = 61;
meas = [3.2 * (-log(rand(stream, n1, 1)) - log(rand(stream, n1, 1))) / 2; ...
    7.9 * (-log(rand(stream, n2, 1)) - log(rand(stream, n2, 1))) / 2];
a = [true(n1, 1); false(n2, 1)];
b = ~a;
end

function localDelete(file)
if isfile(file), delete(file); end
end
