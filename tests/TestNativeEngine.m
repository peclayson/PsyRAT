classdef TestNativeEngine < PsyRATTestBase
    %Tests for the native (non-CmdStan) estimation engines and the engine
    %dispatch backbone: capability detection (psyrat_estimation_engines_available),
    %engine resolution/cascade (psyrat_resolve_engine), the duck-typed fit shim
    %(PsyRATNativeFit), and the native fitlme one-facet engine
    %(psyrat_native_fitlme via psyrat_run_native).
    %
    %None of these launch CmdStan, so they run in the standard unit suite. They
    %do require the Statistics and Machine Learning Toolbox (fitlme); tests that
    %need it are skipped with assumeTrue when it is unavailable so the suite
    %still passes on a minimal install.

    methods (Test)

        % --- capability detection ------------------------------------------
        function testEnginesAvailableShape(testCase)
            a = psyrat_estimation_engines_available();
            for f = {'cmdstan','hmc','fitlme','ad','native'}
                testCase.verifyTrue(isfield(a,f{1}), ...
                    sprintf('avail missing field %s',f{1}));
                testCase.verifyTrue(islogical(a.(f{1})) && isscalar(a.(f{1})), ...
                    sprintf('avail.%s should be a logical scalar',f{1}));
            end
            testCase.verifyTrue(isfield(a,'details') && isstruct(a.details));
            % cmdstan_status is the structured reason behind the cmdstan flag
            testCase.verifyTrue(isfield(a,'cmdstan_status') && ischar(a.cmdstan_status));
            % native is exactly the OR of the two native engines
            testCase.verifyEqual(a.native, a.fitlme || a.hmc);
        end

        % --- engine resolution / cascade -----------------------------------
        function testResolveForcedCmdstanNoDetection(testCase)
            % engine 1 must return 'cmdstan' without consulting availability,
            % so passing an empty avail (which would error if dereferenced)
            % still works.
            spec = localSpec(1,'sing');
            testCase.verifyEqual(psyrat_resolve_engine(1,spec,[]),'cmdstan');
        end

        function testResolveAutoPrefersCmdstan(testCase)
            spec = localSpec(0,'sing');
            av = localMockAvail(true,true,true);
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'cmdstan');
        end

        function testResolveAutoFallsBackToHmcWhenSupported(testCase)
            % The cascade prefers HMC over fitlme when CmdStan is off and BOTH are
            % available and the design supports HMC. 'trt' (case 5) is the one
            % design with both native engines, so it exercises this genuinely.
            spec = localSpec(0,'trt');
            av = localMockAvail(false,true,true); % no cmdstan, hmc+fitlme present
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'hmc');
        end

        function testResolveAutoFitlmeOnlyDesignPicksFitlmeDespiteHmc(testCase)
            % A fitlme-only design ('sing') picks fitlme even when HMC is also
            % installed, because the registry does not list 'hmc' for it.
            spec = localSpec(0,'sing');
            av = localMockAvail(false,true,true); % no cmdstan, hmc+fitlme present
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'fitlme');
        end

        function testResolveAutoFallsBackToFitlme(testCase)
            spec = localSpec(0,'sing');
            av = localMockAvail(false,false,true); % only fitlme available
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'fitlme');
        end

        function testResolveForcedFitlmeUnsupportedDesignErrors(testCase)
            spec = localSpec(2,'sserr'); % per-subject location-scale: not fitlme-doable
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        function testResolveForcedFitlmeUnavailableErrors(testCase)
            spec = localSpec(2,'sing');
            av = localMockAvail(true,true,false); % fitlme not installed
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnavailable');
        end

        function testResolveForcedHmcUnavailableErrors(testCase)
            spec = localSpec(3,'sing');
            av = localMockAvail(true,false,true); % hmc not installed
            testCase.verifyError(@() psyrat_resolve_engine(3,spec,av), ...
                'PsyRAT:engineUnavailable');
        end

        function testResolveNoEngineAvailableErrors(testCase)
            spec = localSpec(0,'sing');
            av = localMockAvail(false,false,false); % nothing available
            testCase.verifyError(@() psyrat_resolve_engine(0,spec,av), ...
                'PsyRAT:noEngineAvailable');
        end

        function testResolveBadEngineCodeErrors(testCase)
            spec = localSpec(0,'sing');
            testCase.verifyError(@() psyrat_resolve_engine(9,spec, ...
                localMockAvail(true,true,true)),'PsyRAT:badEngineCode');
        end

        % --- native HMC: dynrel (case 11) registry + routing ---------------
        function testNativeSupportedDynrelIsHmc(testCase)
            % The one-facet location-scale dynamic-reliability design is the
            % first HMC-only native design; fitlme cannot fit its per-subject
            % heteroscedastic residual.
            testCase.verifyEqual(psyrat_native_supported('dynrel'),{'hmc'});
        end

        function testResolveDynrelAutoPrefersHmc(testCase)
            % With CmdStan off and both native engines present, a dynrel run
            % must cascade to HMC (the design supports HMC, not fitlme).
            spec = localSpec(0,'dynrel');
            av = localMockAvail(false,true,true);
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'hmc');
        end

        function testResolveDynrelForcedHmc(testCase)
            % Forced HMC (engine 3) resolves to HMC when hmcSampler is present.
            spec = localSpec(3,'dynrel');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDynrelForcedFitlmeUnsupportedErrors(testCase)
            % fitlme cannot fit the location-scale dynrel model, so a forced
            % fitlme request for it must error (not silently misroute).
            spec = localSpec(2,'dynrel');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: sserr (case 6) registry + routing -----------------
        function testNativeSupportedSserrIsHmc(testCase)
            % Subject-level error variance is the base location-scale design
            % (KDIM = 0); a per-subject heteroscedastic residual is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('sserr'),{'hmc'});
        end

        function testResolveSserrForcedHmc(testCase)
            spec = localSpec(3,'sserr');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveSserrForcedFitlmeUnsupportedErrors(testCase)
            % fitlme cannot fit the per-subject heteroscedastic residual.
            spec = localSpec(2,'sserr');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff (case 7) registry + routing ------------------
        function testNativeSupportedDiffIsHmc(testCase)
            % Two-event difference (no rescor) is a multivariate location-scale
            % design fitlme cannot fit; HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff'),{'hmc'});
        end

        function testResolveDiffForcedHmc(testCase)
            spec = localSpec(3,'diff');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_rescor (case 7, diffrescor=2) registry/routing -
        function testNativeSupportedDiffRescorIsHmc(testCase)
            % Two-event difference WITH residual covariance is a bivariate
            % location-scale design fitlme cannot fit; HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_rescor'),{'hmc'});
        end

        function testResolveDiffRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel (case 12) registry + routing ----------
        function testNativeSupportedDiffDynrelIsHmc(testCase)
            % Group-level dynamic difference (diff + event-by-dimension slopes on
            % the location-scale residual) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel'),{'hmc'});
        end

        function testResolveDiffDynrelForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr (case 13) registry + routing ----
        function testNativeSupportedDiffDynrelSserrIsHmc(testCase)
            % Subject-level dynamic difference (4-D joint person block, per-subject
            % residual) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr'),{'hmc'});
        end

        function testResolveDiffDynrelSserrForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: dynrel_trt (case 14) registry + routing -----------
        function testNativeSupportedDynrelTrtIsHmc(testCase)
            % Two-facet (trial+occasion) dynamic reliability (locscale + five
            % scalar crossed mean facets) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('dynrel_trt'),{'hmc'});
        end

        function testResolveDynrelTrtForcedHmc(testCase)
            spec = localSpec(3,'dynrel_trt');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDynrelTrtForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'dynrel_trt');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: dod (case 9) registry + routing -------------------
        function testNativeSupportedDodIsHmc(testCase)
            % Four-event difference-of-differences (4-cell location-scale with 8-D
            % person/trial blocks) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('dod'),{'hmc'});
        end

        function testResolveDodForcedHmc(testCase)
            spec = localSpec(3,'dod');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDodForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'dod');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_trt (case 15) registry + routing ------
        function testNativeSupportedDiffDynrelTrtIsHmc(testCase)
            % Group-level two-facet dynamic difference (six crossed 2x2 blocks +
            % dimension slopes) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_trt'),{'hmc'});
        end

        function testResolveDiffDynrelTrtForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_trt');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelTrtForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_trt');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr_trt (case 16) registry + routing -
        function testNativeSupportedDiffDynrelSserrTrtIsHmc(testCase)
            % Subject-level two-facet dynamic difference (4-D person block + five
            % crossed 2x2 factors) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr_trt'),{'hmc'});
        end

        function testResolveDiffDynrelSserrTrtForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr_trt');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrTrtForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr_trt');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_rescor (case 17) registry + routing ---
        function testNativeSupportedDiffDynrelRescorIsHmc(testCase)
            % Concurrent one-facet group-level dynamic difference (bivariate
            % residual + dimension slopes) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_rescor'),{'hmc'});
        end

        function testResolveDiffDynrelRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_trt_rescor (case 18) registry/routing -
        function testNativeSupportedDiffDynrelTrtRescorIsHmc(testCase)
            % Concurrent two-facet group-level dynamic difference (six crossed 2x2
            % factors + per-row bivariate residual) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_trt_rescor'),{'hmc'});
        end

        function testResolveDiffDynrelTrtRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_trt_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelTrtRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_trt_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr_rescor (case 19) registry/routing
        function testNativeSupportedDiffDynrelSserrRescorIsHmc(testCase)
            % Concurrent one-facet subject-level dynamic difference (4-D person
            % block + per-row bivariate residual) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr_rescor'),{'hmc'});
        end

        function testResolveDiffDynrelSserrRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr_trt_rescor (case 20) routing -----
        function testNativeSupportedDiffDynrelSserrTrtRescorIsHmc(testCase)
            % Concurrent two-facet subject-level dynamic difference (4-D person
            % block + five crossed factors + per-row bivariate residual) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr_trt_rescor'),{'hmc'});
        end

        function testResolveDiffDynrelSserrTrtRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr_trt_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrTrtRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr_trt_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr_rho (case 21) registry/routing --
        function testNativeSupportedDiffDynrelSserrRhoIsHmc(testCase)
            % Concurrent one-facet subject-level dynamic difference with a
            % per-subject residual correlation is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr_rho'),{'hmc'});
        end

        function testResolveDiffDynrelSserrRhoForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr_rho');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrRhoForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr_rho');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_dynrel_sserr_trt_rho (case 22) routing -------
        function testNativeSupportedDiffDynrelSserrTrtRhoIsHmc(testCase)
            % Concurrent two-facet subject-level dynamic difference with a
            % per-subject residual correlation is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_dynrel_sserr_trt_rho'),{'hmc'});
        end

        function testResolveDiffDynrelSserrTrtRhoForcedHmc(testCase)
            spec = localSpec(3,'diff_dynrel_sserr_trt_rho');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffDynrelSserrTrtRhoForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_dynrel_sserr_trt_rho');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_sserr (case 8) registry + routing ------------
        function testNativeSupportedDiffSserrIsHmc(testCase)
            % Static subject-level two-event difference (three 2-D blocks +
            % per-subject rho, paired+unpaired) is HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_sserr'),{'hmc'});
        end

        function testResolveDiffSserrForcedHmc(testCase)
            spec = localSpec(3,'diff_sserr');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffSserrForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_sserr');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_trt (case 10, non-concurrent) registry/routing
        function testNativeSupportedDiffTrtIsHmc(testCase)
            % Static two-facet (test-retest) two-event difference, non-concurrent:
            % the KDIM=0 reduction of diff_dynrel_trt (case 15), HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_trt'),{'hmc'});
        end

        function testResolveDiffTrtForcedHmc(testCase)
            spec = localSpec(3,'diff_trt');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffTrtForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_trt');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native HMC: diff_trt_rescor (case 10, concurrent) registry/routing
        function testNativeSupportedDiffTrtRescorIsHmc(testCase)
            % Static concurrent two-facet two-event difference (paired bivariate
            % residual + rescor): the KDIM=0 reduction of diff_dynrel_trt_rescor
            % (case 18), HMC-only.
            testCase.verifyEqual(psyrat_native_supported('diff_trt_rescor'),{'hmc'});
        end

        function testResolveDiffTrtRescorForcedHmc(testCase)
            spec = localSpec(3,'diff_trt_rescor');
            av = localMockAvail(false,true,false);
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveDiffTrtRescorForcedFitlmeUnsupportedErrors(testCase)
            spec = localSpec(2,'diff_trt_rescor');
            av = localMockAvail(true,true,true);
            testCase.verifyError(@() psyrat_resolve_engine(2,spec,av), ...
                'PsyRAT:engineUnsupportedDesign');
        end

        % --- native: trt (case 5) registry + dual-engine routing -----------
        function testNativeSupportedTrtIsHmcAndFitlme(testCase)
            % Plain test-retest is the ONE design with both native engines; HMC
            % is listed first to document the cascade preference.
            testCase.verifyEqual(psyrat_native_supported('trt'),{'hmc','fitlme'});
        end

        function testResolveTrtForcedHmc(testCase)
            spec = localSpec(3,'trt');
            av = localMockAvail(false,true,false); % only hmc installed
            testCase.verifyEqual(psyrat_resolve_engine(3,spec,av),'hmc');
        end

        function testResolveTrtForcedFitlme(testCase)
            % trt SUPPORTS fitlme (unlike the location-scale designs), so a forced
            % fitlme request resolves rather than erroring.
            spec = localSpec(2,'trt');
            av = localMockAvail(false,false,true); % only fitlme installed
            testCase.verifyEqual(psyrat_resolve_engine(2,spec,av),'fitlme');
        end

        function testResolveTrtAutoPrefersHmcOverFitlme(testCase)
            spec = localSpec(0,'trt');
            av = localMockAvail(false,true,true); % no cmdstan, hmc+fitlme present
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'hmc');
        end

        function testResolveTrtAutoFitlmeWhenNoHmc(testCase)
            % With CmdStan and HMC both unavailable, trt still has fitlme as the
            % last-resort fallback.
            spec = localSpec(0,'trt');
            av = localMockAvail(false,false,true); % only fitlme installed
            testCase.verifyEqual(psyrat_resolve_engine(0,spec,av),'fitlme');
        end

        % --- duck-typed fit shim -------------------------------------------
        function testNativeFitExtractAndBlock(testCase)
            draws = struct('mu',(1:5)','sig_u',(6:10)');
            conv = {'name','n_eff','r_hat'; 'x',100,1.0};
            fit = PsyRATNativeFit(draws,conv,'fitlme',struct());
            fit.block(); % no-op, must not error
            testCase.verifyEqual(fit.extract('pars','mu').mu,(1:5)');
            testCase.verifyEqual(fit.extract('pars','sig_u').sig_u,(6:10)');
            testCase.verifyEqual(fit.convstats(0),conv);
            testCase.verifyEqual(fit.engine,'fitlme');
        end

        function testNativeFitMissingParErrors(testCase)
            fit = PsyRATNativeFit(struct('mu',(1:3)'),[],'fitlme',struct());
            testCase.verifyError(@() fit.extract('pars','sig_u'), ...
                'PsyRATNativeFit:missingPar');
        end

        % --- native fitlme one-facet engine --------------------------------
        function testFitlmeOneFacetMatchesDirectReml(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            [data,Tbl] = localSimOneFacet(60,30,2.0,0.7,3.0,1.0,11);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 100;
            fit = psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',12345,'chains',4,'iter',200,'warmup',200);

            % the engine's stored point estimate must equal a direct REML fit
            % exactly (deterministic given the data), validating the extraction.
            % The reference names its method: a bare fitlme call fits by ML
            % (MATLAB's default), and until Q1 (2026-09-11) this comparison was
            % ML against ML, so it could not see that the engine omitted the
            % option too (post-beta review, PBA-04).
            lme = fitlme(Tbl,'meas ~ 1 + (1|id) + (1|trl)','FitMethod','REML');
            testCase.assertEqual(lme.FitMethod,'REML');
            [psi,mse] = covarianceParameters(lme);
            fe = fixedEffects(lme);
            p = fit.meta.point;
            testCase.verifyEqual(p.sig_u,  sqrt(psi{1}(1,1)),'AbsTol',1e-9);
            testCase.verifyEqual(p.sig_trl,sqrt(psi{2}(1,1)),'AbsTol',1e-9);
            testCase.verifyEqual(p.sig_e,  sqrt(mse),        'AbsTol',1e-9);
            testCase.verifyEqual(p.mu,     fe(1),            'AbsTol',1e-9);

            % draws are aligned Bx1 SD vectors named as the case extracts them
            for f = {'mu','sig_u','sig_trl','sig_e'}
                v = fit.extract('pars',f{1}).(f{1});
                testCase.verifySize(v,[100 1]);
                testCase.verifyTrue(all(isfinite(v)));
            end
            % SD components are non-negative
            testCase.verifyTrue(all(fit.extract('pars','sig_u').sig_u >= 0));

            % convergence cell passes psyrat_checkconv's thresholds
            c = fit.convstats(0);
            testCase.verifyLessThan(c{2,3},1.1);        % r_hat
            testCase.verifyGreaterThanOrEqual(c{2,2},40); % n_eff >= 10*nchains
            testCase.verifyEqual(fit.engine,'fitlme');
        end

        function testFitlmeUsesReml(testCase)
            % Q1 (post-beta review, PBA-04): the engine must fit by REML, as its
            % method label and every document say. Both references name their
            % method so neither can repeat an omitted option, and the ML fit is
            % the differential: the fixture must separate the two estimators,
            % or agreeing with the engine would prove nothing.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            [data,Tbl] = localSimOneFacet(60,30,2.0,0.7,3.0,1.0,11);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 10;
            fit = psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',12345,'chains',4,'iter',200,'warmup',200);
            reml = fitlme(Tbl,'meas ~ 1 + (1|id) + (1|trl)','FitMethod','REML');
            ml   = fitlme(Tbl,'meas ~ 1 + (1|id) + (1|trl)','FitMethod','ML');
            testCase.assertEqual(reml.FitMethod,'REML');
            testCase.assertEqual(ml.FitMethod,'ML');
            [psi_reml,~] = covarianceParameters(reml);
            [psi_ml,~]   = covarianceParameters(ml);
            sig_u_reml = sqrt(psi_reml{1}(1,1));
            sig_u_ml   = sqrt(psi_ml{1}(1,1));
            testCase.assertGreaterThan(abs(sig_u_reml - sig_u_ml),1e-6, ...
                'fixture does not separate REML from ML; the test would be vacuous');
            p = fit.meta.point;
            testCase.verifyEqual(p.sig_u,sig_u_reml,'AbsTol',1e-9, ...
                'the engine did not return the REML person SD');
            testCase.verifyGreaterThan(abs(p.sig_u - sig_u_ml),1e-6, ...
                'the engine returned the ML person SD under a REML label');
            testCase.verifyEqual(fit.meta.method,'fitlme_reml_parametric_bootstrap');
        end

        % --- Q3: failed bootstrap refits are dropped behind a floor -----------
        % A test-local shadow of fitlme (first on the path for the duration of
        % the test, see localFitlmeShadow) counts calls and throws on chosen
        % call numbers. Call 1 is the original fit; calls 2..B+1 are the
        % bootstrap refits. The shadow forwards everything else to the real
        % fitlme through a handle captured before it was shadowed.

        function testBootstrapFailuresAreDroppedAndCounted(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            shadow = localFitlmeShadow(testCase, [3 5]);   %#ok<NASGU> two refits fail
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 20;
            fit = testCase.verifyWarning(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',21,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeBootstrapFailures');
            for f = {'mu','sig_u','sig_trl','sig_e'}
                v = fit.extract('pars',f{1}).(f{1});
                testCase.verifySize(v,[18 1], ...
                    sprintf('%s must carry only the 18 successful replicates',f{1}));
            end
            % no returned draw is the point estimate any more
            testCase.verifyFalse(any(fit.extract('pars','sig_u').sig_u == fit.meta.point.sig_u));
            testCase.verifyEqual(fit.meta.bootstrap_reps,20);
            testCase.verifyEqual(fit.meta.bootstrap_ok,18);
            testCase.verifyEqual(fit.meta.bootstrap_failed,2);
            testCase.verifyEqual(fit.meta.bootstrap_fail_ids,{'PsyRATTest:injectedRefitFailure'});
        end

        function testBootstrapSingleFailureWarns(testCase)
            % the strict "more than 10%" rule is gone: one failure is disclosed
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            shadow = localFitlmeShadow(testCase, 4);   %#ok<NASGU>
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 20;
            fit = testCase.verifyWarning(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',21,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeBootstrapFailures');
            testCase.verifyEqual(fit.meta.bootstrap_ok,19);
        end

        function testBootstrapFloorRefusesTheRun(testCase)
            % 20 requested, floor ceil(0.9*20) = 18 successes; four failures
            % leave 16 and the run is refused with a named error
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            shadow = localFitlmeShadow(testCase, 3:6);   %#ok<NASGU>
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 20;
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',21,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeBootstrapFloor');
        end

        function testBootstrapFloorRequires200WhenRequested(testCase)
            % at B >= 200 the floor is max(ceil(0.9*B), 200): with 220 requested,
            % 20 failures leave 200 (accepted), 21 leave 199 (refused)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(12,6,2.0,0.7,3.0,1.0,9);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 220;
            shadow = localFitlmeShadow(testCase, 2:21);   %#ok<NASGU>
            fit = testCase.verifyWarning(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',4,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeBootstrapFailures');
            testCase.verifyEqual(fit.meta.bootstrap_ok,200);
            testCase.verifySize(fit.extract('pars','sig_u').sig_u,[200 1]);
            clear shadow
            shadow = localFitlmeShadow(testCase, 2:22);   %#ok<NASGU>
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',4,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeBootstrapFloor');
        end

        function testBootstrapShadowIsTransparentWithNoFailures(testCase)
            % control: with no injected failure the shadowed run is bit-identical
            % to the unshadowed one, so the shadow itself changes nothing
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 15;
            f0 = psyrat_run_native('fitlme',spec,'data',data,'seed',21, ...
                'chains',4,'iter',50,'warmup',50);
            shadow = localFitlmeShadow(testCase, []);   %#ok<NASGU>
            f1 = psyrat_run_native('fitlme',spec,'data',data,'seed',21, ...
                'chains',4,'iter',50,'warmup',50);
            testCase.verifyEqual(f1.extract('pars','sig_u').sig_u, ...
                f0.extract('pars','sig_u').sig_u);
            testCase.verifyEqual(f1.meta.bootstrap_ok,15);
            testCase.verifyEqual(f1.meta.bootstrap_failed,0);
        end

        function testComputevarcompStampsEngineRecord(testCase)
            % Q3: the estimation core stamps the engine's own record beside the
            % engine label (REL.engine_meta), so the exported headers, the
            % runconfig sidecar and the viewer notice can name the achieved
            % bootstrap count. A native one-facet run through the full core.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,17);
            ids = arrayfun(@(k) sprintf('S%02d',k), data.id, 'UniformOutput', false);
            T = table(ids, data.meas, 'VariableNames', {'id','meas'});
            rel = psyrat_computevarcomp('data',T,'engine',2,'bootstrap_reps',12, ...
                'chains',2,'warmup',10,'sampling',10,'seed',12345,'verbose',1,'showgui',0);
            testCase.verifyEqual(rel.engine,'fitlme');
            testCase.verifyEqual(rel.engine_meta.bootstrap_reps,12);
            testCase.verifyEqual(rel.engine_meta.bootstrap_ok,12);
            testCase.verifyEqual(rel.engine_meta.bootstrap_failed,0);
            testCase.verifySize(rel.out.sig_u,[12 1]);
        end

        function testEveryRunKeepsItsStanProgram(testCase)
            % The header of psyrat_computevarcomp promises stan_in for every run.
            % The two designs that are fitted as one table did not store it (G239).
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,17);
            ids = arrayfun(@(k) sprintf('S%02d',k), data.id, 'UniformOutput', false);
            T = table(ids, data.meas, 'VariableNames', {'id','meas'});
            run = {'engine',2,'bootstrap_reps',12,'chains',2,'warmup',10, ...
                'sampling',10,'seed',12345,'verbose',1,'showgui',0};
            rel = psyrat_computevarcomp('data',T,run{:});
            testCase.assertTrue(isfield(rel,'stan_in'), 'One session of single trials.');
            testCase.verifyTrue(any(contains(rel.stan_in,'sig_trl')));
            T.weight = 4 + mod(data.trl,3);
            rel = psyrat_computevarcomp('data',T,'splits',3,run{:});
            testCase.assertTrue(isfield(rel,'stan_in'), 'One session of nonparallel splits.');
            testCase.verifyTrue(any(contains(rel.stan_in,'sig_splitxid')));
        end

        function testFitlmeReproducibleWithSeed(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(40,20,2.0,0.7,3.0,1.0,7);
            spec = localSpec(2,'sing'); spec.opts.bootstrap_reps = 50;
            f1 = psyrat_run_native('fitlme',spec,'data',data,'seed',999, ...
                'chains',4,'iter',100,'warmup',100);
            f2 = psyrat_run_native('fitlme',spec,'data',data,'seed',999, ...
                'chains',4,'iter',100,'warmup',100);
            testCase.verifyEqual(f1.extract('pars','sig_u').sig_u, ...
                f2.extract('pars','sig_u').sig_u);
        end

        function testFitlmeFacetEmitsSuffixedDraws(testCase)
            % cases 2-3 (group/event): the engine fits each stratum and emits
            % per-stratum suffixed draws (mu_G1, sig_u_G2, ...) matching the
            % multi-stratum case extraction.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = struct();
            for i = 1:2
                d = localSimOneFacet(30,15,2.0,0.7,3.0,1.0,20+i);
                data.(sprintf('id_G%d',i))   = d.id;
                data.(sprintf('trl_G%d',i))  = d.trl;
                data.(sprintf('meas_G%d',i)) = d.meas;
            end
            spec = localSpec(2,'sing_facet');
            spec.design.suffix = 'G';
            spec.design.nstrata = 2;
            spec.opts.bootstrap_reps = 60;
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',5, ...
                'chains',4,'iter',100,'warmup',100);
            for i = 1:2
                for f = {'mu','sig_u','sig_trl','sig_e'}
                    nm = sprintf('%s_G%d',f{1},i);
                    v = fit.extract('pars',nm).(nm);
                    testCase.verifySize(v,[60 1]);
                    testCase.verifyTrue(all(isfinite(v)));
                end
            end
            c = fit.convstats(0);
            testCase.verifyLessThan(c{2,3},1.1);
            testCase.verifyEqual(fit.engine,'fitlme');
        end

        function testFitlmeFacetRequiresSpecFields(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = struct('id_G1',1,'trl_G1',1,'meas_G1',1);
            spec = localSpec(2,'sing_facet'); % missing suffix/nstrata
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',1,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeFacetSpec');
        end

        function testFitlmeSplitsRecoversAndRequiresWeight(testCase)
            % nonparallel splits (case 23): emits mu/sig_u/sig_trl/sig_splitxid/
            % sig_err draws and requires a weight field.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimSplits(40,6,12);
            spec = localSpec(2,'splits'); spec.opts.bootstrap_reps = 40;
            ws = warning('off','PsyRAT:fitlmeSplitsIdentifiability');
            cleanup = onCleanup(@() warning(ws));
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',3, ...
                'chains',4,'iter',100,'warmup',100);
            for f = {'mu','sig_u','sig_trl','sig_splitxid','sig_err'}
                v = fit.extract('pars',f{1}).(f{1});
                testCase.verifySize(v,[40 1]);
                testCase.verifyTrue(all(isfinite(v)));
            end
            testCase.verifyEqual(fit.engine,'fitlme');
            % weight-required guard
            nodata = rmfield(data,'weight');
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',nodata,'seed',3,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeSplitsWeight');
        end

        function testFitlmeSplitsTrtRecoversAndRequiresWeight(testCase)
            % splits test-retest (case 24): emits pop_int + 8 SD components and
            % requires a weight field.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimSplitsTrt(15,2,4,4);
            spec = localSpec(2,'splits_trt'); spec.opts.bootstrap_reps = 30;
            ws = warning('off','PsyRAT:fitlmeSplitsIdentifiability');
            w2 = warning('off','PsyRAT:fitlmeTrtFewOccasions');
            cleanup = onCleanup(@() warning([ws w2]));
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',1, ...
                'chains',4,'iter',60,'warmup',60);
            nm = {'pop_int','sig_id','sig_occ','sig_trl','sig_trlxid', ...
                'sig_occxid','sig_trlxocc','sig_posxid','sig_err'};
            for k = 1:numel(nm)
                v = fit.extract('pars',nm{k}).(nm{k});
                testCase.verifySize(v,[30 1]);
                testCase.verifyTrue(all(isfinite(v)));
            end
            nodata = rmfield(data,'weight');
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',nodata,'seed',1,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeSplitsTrtWeight');
        end

        function testHmcHarnessRecoversAndConverges(testCase)
            % Phase 2 sampling harness (psyrat_hmc_sample): recovers a known
            % Gaussian's mean/SD, reports R-hat near 1 with a usable n_eff, and
            % is reproducible for a fixed seed.
            testCase.assumeTrue(exist('hmcSampler','file') > 0, ...
                'hmcSampler (Statistics and Machine Learning Toolbox) not available.');
            rng(1); N = 200; y = 3.0 + 2.0*randn(N,1);
            f = @(th) localGaussLp(th,y,N);
            [draws,conv] = psyrat_hmc_sample(f,[0;0],2,300,400,123,[1 2],{'mu','logsig'});
            testCase.verifySize(draws,[800 2]);
            testCase.verifyEqual(mean(draws(:,1)),3.0,'AbsTol',0.4);
            testCase.verifyEqual(mean(exp(draws(:,2))),2.0,'AbsTol',0.5);
            testCase.verifyLessThan(conv{2,3},1.1);          % r_hat
            testCase.verifyGreaterThan(conv{2,2},40);        % n_eff
            [d2,~] = psyrat_hmc_sample(f,[0;0],2,300,400,123,[1 2],{'mu','logsig'});
            testCase.verifyEqual(draws,d2);                  % reproducible
        end

        function testFitlmeUnsupportedDesignErrors(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3);
            spec = localSpec(2,'sserr');
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',data,'seed',1,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeUnsupportedDesign');
        end

        function testFitlmeTrtRecoversAndGuardsWeight(testCase)
            % test-retest fitter: recovers the 7 components + intercept, matches
            % a direct REML fit, and refuses a weighted (splits) data struct.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimTrt(25,2,12,5);
            spec = localSpec(2,'trt'); spec.opts.bootstrap_reps = 40;
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',7, ...
                'chains',4,'iter',100,'warmup',100);
            names = {'pop_int','sig_id','sig_occ','sig_trl','sig_trlxid', ...
                'sig_occxid','sig_trlxocc','sig_err'};
            for k = 1:numel(names)
                v = fit.extract('pars',names{k}).(names{k});
                testCase.verifySize(v,[40 1]);
                testCase.verifyTrue(all(isfinite(v)));
            end
            % point estimate equals a direct REML fit (deterministic extraction)
            Tbl = table(data.meas(:),categorical(data.id(:)),categorical(data.occ(:)), ...
                categorical(data.trl(:)),categorical(data.trlxid(:)), ...
                categorical(data.occxid(:)),categorical(data.trlxocc(:)), ...
                'VariableNames',{'meas','id','occ','trl','trlxid','occxid','trlxocc'});
            % (the reference names its method, as in the one-facet test: Q1)
            lme = fitlme(Tbl,['meas ~ 1 + (1|id)+(1|occ)+(1|trl)+(1|trlxid)+' ...
                '(1|occxid)+(1|trlxocc)'],'FitMethod','REML');
            testCase.assertEqual(lme.FitMethod,'REML');
            [psi,mse] = covarianceParameters(lme);
            testCase.verifyEqual(fit.meta.point.sig_id, sqrt(psi{1}(1,1)),'AbsTol',1e-9);
            testCase.verifyEqual(fit.meta.point.sig_err, sqrt(mse),'AbsTol',1e-9);
            % weight-guard: a splits data struct must be refused, not silently fit
            wdata = data; wdata.weight = ones(numel(data.meas),1);
            testCase.verifyError(@() psyrat_run_native('fitlme',spec, ...
                'data',wdata,'seed',7,'chains',4,'iter',50,'warmup',50), ...
                'PsyRAT:fitlmeTrtWeighted');
        end

        % --- G225: every estimate against a direct REML fit, and every draw
        % column against its own estimate -----------------------------------

        function testFitlmeTrtMatchesDirectRemlAllComponents(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimTrt(20,5,6,5);          % five occasions: no few-occasions caveat
            spec = localSpec(2,'trt'); spec.opts.bootstrap_reps = 20;
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',7, ...
                'chains',4,'iter',100,'warmup',100);
            Tbl = table(data.meas(:),categorical(data.id(:)),categorical(data.occ(:)), ...
                categorical(data.trl(:)),categorical(data.trlxid(:)), ...
                categorical(data.occxid(:)),categorical(data.trlxocc(:)), ...
                'VariableNames',{'meas','id','occ','trl','trlxid','occxid','trlxocc'});
            lme = fitlme(Tbl,['meas ~ 1 + (1|id)+(1|occ)+(1|trl)+(1|trlxid)+' ...
                '(1|occxid)+(1|trlxocc)'],'FitMethod','REML');
            testCase.assertEqual(lme.FitMethod,'REML');
            [psi,mse] = covarianceParameters(lme);
            names = {'sig_id','sig_occ','sig_trl','sig_trlxid','sig_occxid','sig_trlxocc'};
            p = fit.meta.point;
            testCase.verifyEqual(p.pop_int,fixedEffects(lme),'AbsTol',1e-9,'pop_int');
            for k = 1:numel(names)
                testCase.verifyEqual(p.(names{k}),sqrt(psi{k}(1,1)),'AbsTol',1e-9,names{k});
            end
            testCase.verifyEqual(p.sig_err,sqrt(mse),'AbsTol',1e-9,'sig_err');
            localAssertDistinct(testCase,[cellfun(@(n) p.(n),names) p.sig_err],'trt');
        end

        function testFitlmeSplitsMatchesDirectRemlAllComponents(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimSplits(40,6,12);
            spec = localSpec(2,'splits'); spec.opts.bootstrap_reps = 20;
            ws = warning('off','PsyRAT:fitlmeSplitsIdentifiability');
            cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',3, ...
                'chains',4,'iter',100,'warmup',100);
            [~,~,sx] = unique([data.id data.trl],'rows');
            Tbl = table(data.meas(:),categorical(data.id(:)),categorical(data.trl(:)), ...
                categorical(sx),'VariableNames',{'meas','id','trl','splitxid'});
            lme = fitlme(Tbl,'meas ~ 1 + (1|id) + (1|trl) + (1|splitxid)', ...
                'Weights',data.weight(:),'FitMethod','REML');
            testCase.assertEqual(lme.FitMethod,'REML');
            [psi,mse] = covarianceParameters(lme);
            p = fit.meta.point;
            testCase.verifyEqual(p.mu,fixedEffects(lme),'AbsTol',1e-9,'mu');
            testCase.verifyEqual(p.sig_u,sqrt(psi{1}(1,1)),'AbsTol',1e-9,'sig_u');
            testCase.verifyEqual(p.sig_trl,sqrt(psi{2}(1,1)),'AbsTol',1e-9,'sig_trl');
            testCase.verifyEqual(p.sig_splitxid,sqrt(psi{3}(1,1)),'AbsTol',1e-9,'sig_splitxid');
            testCase.verifyEqual(p.sig_err,sqrt(mse),'AbsTol',1e-9,'sig_err');
            localAssertDistinct(testCase,[p.sig_u p.sig_trl p.sig_splitxid p.sig_err],'splits');
        end

        function testFitlmeSplitsTrtMatchesDirectRemlAllComponents(testCase)
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            data = localSimSplitsTrtPlanted(20,5,4,9);   % every component planted
            spec = localSpec(2,'splits_trt'); spec.opts.bootstrap_reps = 20;
            ws = warning('off','PsyRAT:fitlmeSplitsIdentifiability');
            cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',1, ...
                'chains',4,'iter',60,'warmup',60);
            [~,~,pos] = unique([data.id data.occ data.trl],'rows');
            Tbl = table(data.meas(:),categorical(data.id(:)),categorical(data.occ(:)), ...
                categorical(data.trl(:)),categorical(data.trlxid(:)), ...
                categorical(data.occxid(:)),categorical(data.trlxocc(:)),categorical(pos), ...
                'VariableNames',{'meas','id','occ','trl','trlxid','occxid','trlxocc','posxid'});
            lme = fitlme(Tbl,['meas ~ 1 + (1|id) + (1|occ) + (1|trl) + (1|trlxid) + ' ...
                '(1|occxid) + (1|trlxocc) + (1|posxid)'], ...
                'Weights',data.weight(:),'FitMethod','REML');
            testCase.assertEqual(lme.FitMethod,'REML');
            [psi,mse] = covarianceParameters(lme);
            names = {'sig_id','sig_occ','sig_trl','sig_trlxid','sig_occxid', ...
                'sig_trlxocc','sig_posxid'};
            p = fit.meta.point;
            testCase.verifyEqual(p.pop_int,fixedEffects(lme),'AbsTol',1e-9,'pop_int');
            for k = 1:numel(names)
                testCase.verifyEqual(p.(names{k}),sqrt(psi{k}(1,1)),'AbsTol',1e-9,names{k});
            end
            testCase.verifyEqual(p.sig_err,sqrt(mse),'AbsTol',1e-9,'sig_err');
            localAssertDistinct(testCase,[cellfun(@(n) p.(n),names) p.sig_err],'splits_trt');
        end

        function testFitlmeFacetPointsMatchDirectRemlPerStratum(testCase)
            % grouped one-facet: each stratum's point estimate is its own direct
            % REML fit, and its draws sit nearer its own estimate than the other's
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            sz = [30 15 3.0 3.0 21; 24 10 1.0 1.5 22];   % NSUB NTRL sigU sigE seed
            data = struct(); T = cell(1,2);
            for i = 1:2
                [d,T{i}] = localSimOneFacet(sz(i,1),sz(i,2),sz(i,3),0.7,sz(i,4),1.0,sz(i,5));
                data.(sprintf('id_G%d',i))   = d.id;
                data.(sprintf('trl_G%d',i))  = d.trl;
                data.(sprintf('meas_G%d',i)) = d.meas;
            end
            spec = localSpec(2,'sing_facet');
            spec.design.suffix = 'G'; spec.design.nstrata = 2;
            spec.opts.bootstrap_reps = 40;
            fit = psyrat_run_native('fitlme',spec,'data',data,'seed',5, ...
                'chains',4,'iter',100,'warmup',100);
            for i = 1:2
                lme = fitlme(T{i},'meas ~ 1 + (1|id) + (1|trl)','FitMethod','REML');
                testCase.assertEqual(lme.FitMethod,'REML');
                [psi,mse] = covarianceParameters(lme);
                p = fit.meta.points{i};
                testCase.verifyEqual(p.mu,fixedEffects(lme),'AbsTol',1e-9);
                testCase.verifyEqual(p.sig_u,sqrt(psi{1}(1,1)),'AbsTol',1e-9);
                testCase.verifyEqual(p.sig_trl,sqrt(psi{2}(1,1)),'AbsTol',1e-9);
                testCase.verifyEqual(p.sig_e,sqrt(mse),'AbsTol',1e-9);
                alt = fit.meta.points{3-i};
                for f = {'sig_u','sig_e'}
                    nm = sprintf('%s_G%d',f{1},i);
                    dv = fit.extract('pars',nm).(nm);
                    testCase.verifyLessThan(abs(mean(dv)-p.(f{1})), abs(mean(dv)-alt.(f{1})), ...
                        sprintf('%s draws belong to the other stratum',nm));
                end
            end
        end

        function testBootstrapReplayGivesEachDrawColumnItsOwnEstimate(testCase)
            % Every bootstrap refit gets the ORIGINAL table, so every refit returns
            % the original estimates and each draw column must equal its own point
            % estimate. A swap of two draw assignments cannot hide: the point
            % estimates are asserted distinct, so the columns differ.
            testCase.assumeTrue(localHasFitlme(), ...
                'Statistics and Machine Learning Toolbox (fitlme) not available.');
            ws = [warning('off','PsyRAT:fitlmeSplitsIdentifiability') ...
                warning('off','PsyRAT:fitlmeTrtFewOccasions')];
            cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>
            B = 8;
            cases = {'sing', localSimOneFacet(20,10,2.0,0.7,3.0,1.0,3); ...
                     'trt', localSimTrt(20,5,6,5); ...
                     'splits', localSimSplits(40,6,12); ...
                     'splits_trt', localSimSplitsTrtPlanted(20,5,4,9)};
            for k = 1:size(cases,1)
                key = cases{k,1};
                spec = localSpec(2,key); spec.opts.bootstrap_reps = B;
                shadow = localFitlmeReplayShadow(testCase);   %#ok<NASGU>
                fit = psyrat_run_native('fitlme',spec,'data',cases{k,2},'seed',5, ...
                    'chains',4,'iter',50,'warmup',50);
                clear shadow
                testCase.assertTrue(fit.meta.original.valid, [key ': original fit not valid']);
                testCase.assertEqual(fit.meta.bootstrap_ok,B,[key ': a refit was dropped']);
                p = fit.meta.point;
                nm = fieldnames(p);
                sg = nm(startsWith(nm,'sig'));
                localAssertDistinct(testCase,cellfun(@(n) p.(n),sg(:)'),key);
                for j = 1:numel(nm)
                    v = fit.extract('pars',nm{j}).(nm{j});
                    testCase.verifyEqual(v,repmat(p.(nm{j}),B,1),'AbsTol',1e-12, ...
                        sprintf('%s: draw column %s is not its own estimate',key,nm{j}));
                end
            end
        end

        % --- registry <-> dispatch consistency -----------------------------
        function testRegistryDispatchConsistency(testCase)
            %Guard the registry <-> dispatch agreement: every design key
            %psyrat_native_supported recognizes must be dispatchable by the
            %engine(s) it lists, and the engines must not silently lack a case.
            %The same key string is spelled at the psyrat_run_stan case site, in
            %the registry, and in the psyrat_native_hmc / psyrat_native_fitlme
            %switches; this catches drift here rather than mid-run on a long fit.
            %
            %THIS TEST COVERS THE LAST TWO OF THOSE THREE. The CASE SITE leg is
            %pinned by TestStanModelSnapshots.testNativeKeyMatchesCaseSite, which
            %captures the key each analysis actually passes and checks it against
            %a golden map AND against the registry list below. Both are needed: a
            %key mistyped at the case site is not an error at run time, it simply
            %returns no engine, so without that test a design silently becomes
            %CmdStan-only with every suite still green.
            %Each dispatcher is probed with empty data and the key is asserted
            %RECOGNIZED - it fails with a data/field error, NOT the
            %"unsupported/not-implemented" guard - without running a real fit.
            keys = psyrat_native_supported();
            testCase.verifyNotEmpty(keys, ...
                'psyrat_native_supported() must enumerate the design keys');
            for i = 1:numel(keys)
                key = keys{i};
                engines = psyrat_native_supported(key);
                testCase.verifyNotEmpty(engines, sprintf( ...
                    'registry returned no engine for enumerated key ''%s''',key));
                if ismember('hmc',engines)
                    testCase.verifyFalse(localDispatchRejects( ...
                        @() psyrat_native_hmc(struct('key',key),struct(), ...
                            12345,4,50,50,struct()),'PsyRAT:hmcNotImplemented'), ...
                        sprintf(['registry lists hmc for ''%s'' but ' ...
                        'psyrat_native_hmc has no matching dispatch case'],key));
                end
                if ismember('fitlme',engines)
                    testCase.verifyFalse(localDispatchRejects( ...
                        @() psyrat_native_fitlme(struct('key',key),struct(), ...
                            12345,4,struct('bootstrap_reps',100)), ...
                        'PsyRAT:fitlmeUnsupportedDesign'), ...
                        sprintf(['registry lists fitlme for ''%s'' but ' ...
                        'psyrat_native_fitlme has no matching dispatch case'],key));
                end
            end
        end

        function testResolveAutoTooOldCmdstanErrors(testCase)
            %The status 'tooold' must stop the auto path rather than let it fall
            %back to an approximate native engine, even when one is available.
            %The registry gives this status only when the caller asks for a
            %minimum above the pinned CmdStan. An installation of another version
            %counts as 'absent', and then the auto path does fall back
            %(TestV240Pin/anOlderReleaseAloneCountsAsAbsent).
            spec = localSpec(0,'sing');
            av = localMockAvail(false,true,true);   % cmdstan unavailable...
            av.cmdstan_status = 'tooold';           % ...because it is too old
            testCase.verifyError(@() psyrat_resolve_engine(0,spec,av), ...
                'PsyRAT:cmdstanVersion');
        end

    end
end

% =============================== helpers =====================================
function spec = localSpec(engine,key)
spec = struct('engine',engine, ...
    'design',struct('key',key), ...
    'opts',struct('bootstrap_reps',100,'hmc_gradient','auto'));
end

function av = localMockAvail(cmdstan,hmc,fitlme)
%Build a mock availability struct (ad irrelevant to resolution). cmdstan_status
%mirrors the production field: 'ok' when CmdStan is available, 'absent' otherwise
%(so the auto cascade's too-old gate is not triggered by these mocks; the gate
%test sets cmdstan_status = 'tooold' explicitly).
if cmdstan
    cmdstan_status = 'ok';
else
    cmdstan_status = 'absent';
end
av = struct('cmdstan',logical(cmdstan),'cmdstan_status',cmdstan_status, ...
    'hmc',logical(hmc),'fitlme',logical(fitlme),'ad',false, ...
    'native',logical(hmc)||logical(fitlme), ...
    'details',struct('cmdstan','cmdstan(mock)','hmc','hmc(mock)', ...
        'fitlme','fitlme(mock)','ad','ad(mock)'));
end

function tf = localDispatchRejects(fn,unsupportedId)
%Run fn (a native-engine call with deliberately empty data) and report whether it
%failed with the "engine does not implement this design" guard. A RECOGNIZED key
%reaches its builder and fails with some OTHER error (a missing data field), so
%this returns false; an UNRECOGNIZED key hits the dispatch otherwise branch
%(unsupportedId), so this returns true.
tf = false;
try
    fn();
catch err
    tf = strcmp(err.identifier,unsupportedId);
end
end

function tf = localHasFitlme()
tf = (exist('fitlme','file') > 0) && license('test','Statistics_Toolbox');
end

function [lp,g] = localGaussLp(th,y,N)
%Log-density + gradient of y ~ N(mu, exp(logsig)) over theta = [mu; logsig],
%used to exercise the HMC harness against a target with a known answer.
mu = th(1); ls = th(2); s2 = exp(2*ls); r = y - mu;
lp = -0.5*N*log(2*pi) - N*ls - 0.5*sum(r.^2)/s2;
g = [ sum(r)/s2; -N + sum(r.^2)/s2 ];
end

function data = localSimSplitsTrt(NSUB,NOCC,NSPL,seed)
%Simulate a splits test-retest dataset (person x occasion x split; split-mean
%score with residual var sig_err^2/n_i) and build the case-24 Stan data struct.
rng(seed,'twister');
[ID,OCC,SP] = ndgrid(1:NSUB,1:NOCC,1:NSPL);
id = ID(:); occ = OCC(:); spl = SP(:); N = numel(id);
[~,~,txi] = unique([spl id],'rows');
[~,~,oxi] = unique([occ id],'rows');
[~,~,txo] = unique([spl occ],'rows');
w = randi([6 24],N,1);
uid=2.0*randn(NSUB,1); uocc=0.5*randn(NOCC,1); usp=0.6*randn(NSPL,1);
meas = 1.0 + uid(id) + uocc(occ) + usp(spl) + (3.0./sqrt(w)).*randn(N,1);
data = struct('NOBS',N,'NSUB',NSUB,'NOCC',NOCC,'NTRL',NSPL,'id',id,'occ',occ, ...
    'trl',spl,'trlxid',txi,'occxid',oxi,'trlxocc',txo,'meas',meas,'weight',w);
end

function data = localSimSplits(NSUB,NSPL,seed)
%Simulate a nonparallel-splits dataset (one row per person x split; the score is
%a split mean of n_i items so its residual variance is sig_err^2 / n_i) and build
%the case-23 Stan data struct.
rng(seed,'twister');
[ID,SP] = ndgrid(1:NSUB,1:NSPL);
id = ID(:); spl = SP(:); N = numel(id);
sigP=2.0; sigS=0.5; sigSX=0.8; sigE=3.0; mu=1.0;
uid = sigP*randn(NSUB,1); us = sigS*randn(NSPL,1); usx = sigSX*randn(N,1);
w = randi([5 30],N,1);
meas = mu + uid(id) + us(spl) + usx + (sigE./sqrt(w)).*randn(N,1);
data = struct('NOBS',N,'NSUB',NSUB,'NTRL',NSPL,'id',id,'trl',spl, ...
    'meas',meas,'weight',w);
end

function data = localSimTrt(NSUB,NOCC,NTRL,seed)
%Simulate a balanced test-retest (subject x occasion x trial) dataset and build
%the case-5 Stan data struct (id/occ/trl + the three interaction-level indices).
rng(seed,'twister');
[ID,OCC,TRL] = ndgrid(1:NSUB,1:NOCC,1:NTRL);
id = ID(:); occ = OCC(:); trl = TRL(:);
N = numel(id);
[~,~,trlxid]  = unique([trl id],'rows');
[~,~,occxid]  = unique([occ id],'rows');
[~,~,trlxocc] = unique([trl occ],'rows');
sP=2.0; sO=0.5; sT=0.6; sTI=0.4; sOI=0.4; sTO=0.3; sE=1.5; mu=1.0;
uid=sP*randn(NSUB,1); uocc=sO*randn(NOCC,1); utrl=sT*randn(NTRL,1);
utrlxid=sTI*randn(max(trlxid),1); uoccxid=sOI*randn(max(occxid),1);
utrlxocc=sTO*randn(max(trlxocc),1);
meas = mu + uid(id) + uocc(occ) + utrl(trl) + utrlxid(trlxid) + ...
    uoccxid(occxid) + utrlxocc(trlxocc) + sE*randn(N,1);
data = struct('NOBS',N,'NSUB',NSUB,'NOCC',NOCC,'NTRL',NTRL, ...
    'id',id,'occ',occ,'trl',trl,'trlxid',trlxid,'occxid',occxid, ...
    'trlxocc',trlxocc,'meas',meas);
end

function [data,Tbl] = localSimOneFacet(NSUB,NTRL,sigU,sigT,sigE,mu,seed)
%Simulate a balanced one-facet (person x trial) dataset and return both the
%Stan-style data struct the case builds and the long table.
rng(seed,'twister');
u = sigU*randn(NSUB,1);
t = sigT*randn(NTRL,1);
id = repelem((1:NSUB)',NTRL);
trl = repmat((1:NTRL)',NSUB,1);
meas = mu + u(id) + t(trl) + sigE*randn(NSUB*NTRL,1);
data = struct('NOBS',numel(meas),'NSUB',NSUB,'NTRL',NTRL, ...
    'id',id,'trl',trl,'meas',meas);
Tbl = table(meas,categorical(id),categorical(trl), ...
    'VariableNames',{'meas','id','trl'});
end

function data = localSimSplitsTrtPlanted(NSUB,NOCC,NSPL,seed)
%Splits test-retest data with EVERY component planted at a different size, so no
%two estimates are both zero (the existing localSimSplitsTrt plants only three
%main effects, leaving four components at zero). Case-24 data struct.
rng(seed,'twister');
[ID,OCC,SP] = ndgrid(1:NSUB,1:NOCC,1:NSPL);
id = ID(:); occ = OCC(:); spl = SP(:); N = numel(id);
[~,~,txi] = unique([spl id],'rows');
[~,~,oxi] = unique([occ id],'rows');
[~,~,txo] = unique([spl occ],'rows');
w = randi([6 24],N,1);
uid = 2.0*randn(NSUB,1);  uocc = 1.0*randn(NOCC,1);  usp = 1.2*randn(NSPL,1);
utxi = 0.9*randn(max(txi),1); uoxi = 0.7*randn(max(oxi),1);
utxo = 0.5*randn(max(txo),1); upos = 1.5*randn(N,1);
meas = 1.0 + uid(id) + uocc(occ) + usp(spl) + utxi(txi) + uoxi(oxi) + ...
    utxo(txo) + upos + (3.0./sqrt(w)).*randn(N,1);
data = struct('NOBS',N,'NSUB',NSUB,'NOCC',NOCC,'NTRL',NSPL,'id',id,'occ',occ, ...
    'trl',spl,'trlxid',txi,'occxid',oxi,'trlxocc',txo,'meas',meas,'weight',w);
end

function localAssertDistinct(testCase,vals,label)
%Two equal estimates (both at the zero boundary, say) would hide a swap of their
%names. At most one may sit at zero, and the rest must differ pairwise.
pos = vals(vals > 1e-8);
testCase.assertLessThanOrEqual(numel(vals)-numel(pos),1,[label ...
    ': more than one estimate is zero; the fixture cannot detect a swap']);
testCase.assertEqual(numel(uniquetol(pos,1e-6,'DataScale',1)),numel(pos),[label ...
    ': two estimates are equal; the fixture cannot detect a swap']);
end

function cleanup = localFitlmeReplayShadow(testCase)
% Like localFitlmeShadow but it never fails a call: the FIRST table seen at each
% height is the original data, and every later call with a table of that height
% fits that first table instead, so each bootstrap refit returns the original
% estimates (G225). Same path, forwarding and cleanup rules as localFitlmeShadow.
d = fullfile(tempname, 'fitlme_shadow');
mkdir(d);
fid = fopen(fullfile(d, 'fitlme.m'), 'w');
testCase.assertGreaterThan(fid, 0, 'could not write the fitlme replay shadow');
fprintf(fid, '%s\n', ...
    'function varargout = fitlme(varargin)', ...
    '%Test shadow (TestNativeEngine, G225): refits the first table seen at each height.', ...
    's = getappdata(0, ''psyrat_test_fitlme_shadow'');', ...
    'k = sprintf(''h%d'', height(varargin{1}));', ...
    'if isfield(s.tbl, k)', ...
    '    varargin{1} = s.tbl.(k);', ...
    'else', ...
    '    s.tbl.(k) = varargin{1};', ...
    '    setappdata(0, ''psyrat_test_fitlme_shadow'', s);', ...
    'end', ...
    'd = fileparts(mfilename(''fullpath''));', ...
    'rmpath(d);', ...
    'restore = onCleanup(@() addpath(d)); %#ok<NASGU>', ...
    '[varargout{1:max(nargout,1)}] = fitlme(varargin{:});', ...
    'end');
fclose(fid);
setappdata(0, 'psyrat_test_fitlme_shadow', struct('calls', 0, 'failAt', [], 'tbl', struct()));
addpath(d);
testCase.assertEqual(which('fitlme'), fullfile(d, 'fitlme.m'), ...
    'the fitlme shadow is not first on the path');
cleanup = onCleanup(@() localRemoveFitlmeShadow(d));
end

function cleanup = localFitlmeShadow(testCase, failAt)
% Put a fitlme shadow FIRST on the path for the duration of the calling test
% (Q3, 2026-09-11). It counts calls and throws PsyRATTest:injectedRefitFailure
% on the call numbers in failAt (call 1 = the original fit; 2..B+1 = the
% bootstrap refits). Every other call is forwarded to the real fitlme by
% taking the shadow off the path for the duration of that call, so the
% forwarding does not depend on function-handle binding rules. which() proves
% the shadow is active, and onCleanup removes it even when the test fails.
d = fullfile(tempname, 'fitlme_shadow');
mkdir(d);
fid = fopen(fullfile(d, 'fitlme.m'), 'w');
testCase.assertGreaterThan(fid, 0, 'could not write the fitlme shadow');
fprintf(fid, '%s\n', ...
    'function varargout = fitlme(varargin)', ...
    '%Test shadow (TestNativeEngine, Q3): counts calls, fails on request, forwards.', ...
    's = getappdata(0, ''psyrat_test_fitlme_shadow'');', ...
    's.calls = s.calls + 1;', ...
    'setappdata(0, ''psyrat_test_fitlme_shadow'', s);', ...
    'if any(s.failAt == s.calls)', ...
    '    error(''PsyRATTest:injectedRefitFailure'', ...', ...
    '        ''injected refit failure at fitlme call %d'', s.calls);', ...
    'end', ...
    'd = fileparts(mfilename(''fullpath''));', ...
    'rmpath(d);', ...
    'restore = onCleanup(@() addpath(d)); %#ok<NASGU>', ...
    '[varargout{1:max(nargout,1)}] = fitlme(varargin{:});', ...
    'end');
fclose(fid);
setappdata(0, 'psyrat_test_fitlme_shadow', struct('calls', 0, 'failAt', failAt));
addpath(d);
testCase.assertEqual(which('fitlme'), fullfile(d, 'fitlme.m'), ...
    'the fitlme shadow is not first on the path');
cleanup = onCleanup(@() localRemoveFitlmeShadow(d));
end

function localRemoveFitlmeShadow(d)
if any(strcmp(strsplit(path, pathsep), d))
    rmpath(d);
end
if isappdata(0, 'psyrat_test_fitlme_shadow')
    rmappdata(0, 'psyrat_test_fitlme_shadow');
end
if exist(d, 'dir')
    rmdir(d, 's');
end
end
