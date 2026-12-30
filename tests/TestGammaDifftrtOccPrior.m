classdef TestGammaDifftrtOccPrior < PsyRATTestBase
    % Occasion-SD prior core of the Gamma two-facet dynamic difference designs
    % (analyses 15/16): validation, the emitted Stan line, and the one-line
    % substitution into the static builder's output.
    methods (Test)
        function testDefaultsDescribeTheRuledPrior(testCase)
            gp = psyrat_default_priors().gamma;
            info = psyrat_gamma_difftrt_occ_prior(gp);
            testCase.verifyEqual(info.family, 'halfnormal');
            testCase.verifyEqual(info.scale, 0.15);
            testCase.verifyEqual(info.stan, 'sd_occ ~ normal(0, 0.15);');
            testCase.verifyEqual(info.label, 'half-normal(0, 0.15)');
        end

        function testHalfTFamilyGivesTheEarlierLine(testCase)
            gp = psyrat_default_priors().gamma;
            gp.dynamic_trt_occ_sd_family = 'halft3'; gp.dynamic_trt_occ_sd_scale = 0.35;
            info = psyrat_gamma_difftrt_occ_prior(gp);
            testCase.verifyEqual(info.stan, 'sd_occ ~ student_t(3, 0, 0.35);');
            testCase.verifyEqual(info.label, 'half-Student-t(3, 0, 0.35)');
        end

        function testStringAndCaseVariantsOfTheFamilyAreAccepted(testCase)
            gp = psyrat_default_priors().gamma;
            for value = {"halfnormal", 'HalfNormal', "HALFT3"}
                gp.dynamic_trt_occ_sd_family = value{1};
                info = psyrat_gamma_difftrt_occ_prior(gp);
                testCase.verifyEqual(info.family, lower(char(value{1})));
            end
        end

        function testSubstitutionReplacesExactlyTheStaticLine(testCase)
            gp = psyrat_default_priors().gamma;
            before = {'sd_trl ~ student_t(3, 0, 0.35);'; sprintf('sd_occ ~ student_t(3, 0, %g);', gp.sig_occ); ...
                'target += -dot_self(square(sd_occ / 1)); // proper quartic SD tail'};
            after = psyrat_gamma_difftrt_occ_prior(gp, before);
            testCase.verifyEqual(after, {before{1}; 'sd_occ ~ normal(0, 0.15);'; before{3}});
        end

        function testSubstitutionFailsWhenTheStaticLineIsMissingOrRepeated(testCase)
            gp = psyrat_default_priors().gamma;
            line = sprintf('sd_occ ~ student_t(3, 0, %g);', gp.sig_occ);
            testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior(gp, {'sd_trl ~ student_t(3, 0, 0.35);'}), ...
                'psyrat:gammaDiffTrtBuilder');
            testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior(gp, {line; line}), ...
                'psyrat:gammaDiffTrtBuilder');
        end

        function testInvalidFamilyOrScaleIsRefused(testCase)
            base = psyrat_default_priors().gamma;
            for value = {'cauchy', '', 1, {}, 'half-normal', ["a" "b"]}
                gp = base; gp.dynamic_trt_occ_sd_family = value{1};
                testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior(gp), 'varargin:gammaDiffTrtPrior');
            end
            for value = {0, -1, Inf, NaN, [1 2], 1i, 'bad', []}
                gp = base; gp.dynamic_trt_occ_sd_scale = value{1};
                testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior(gp), 'varargin:gammaDiffTrtPrior');
            end
            for field = {'dynamic_trt_occ_sd_family', 'dynamic_trt_occ_sd_scale'}
                testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior(rmfield(base, field{1})), 'varargin:gammaDiffTrtPrior');
            end
        end
    end
end
