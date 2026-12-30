classdef TestGammaDifftrtCapture < PsyRATTestBase
    %TESTGAMMADIFFTRTCAPTURE Unit 3: capture, chain order and bounded wait for Gamma 15/16.
    %
    % Covers four new files in subroutines/estimation/:
    %   psyrat_gamma_difftrt_capture         per-stratum draw index, sampler
    %                                        diagnostics, r_occ, joint log-lik,
    %                                        design counts, recording hook
    %   psyrat_gamma_difftrt_chainorder      stored (permuted) draws -> chain
    %                                        order, bound to its stratum
    %   psyrat_gamma_difftrt_chainorder_field  the documented entry point
    %   psyrat_gamma_difftrt_wait            the wait before StanFit.block(),
    %                                        with its own errors for a dead
    %                                        chain
    %
    % No CmdStan is needed. Two kinds of stand-in are used:
    %   - The draws live in a REAL bundled MatlabStan mcmc object, populated
    %     the way TestMatlabStanExtractBound does it (append_helper with
    %     synthetic per-chain arrays), so the permutation relation is checked
    %     against MatlabStan's own permuted and non-permuted extract code. The
    %     fit around it is tests/helpers/PsyRATFakeGammaFit, whose .sim and
    %     .extract use the same mcmc object, as a real StanFit's do. The
    %     stored b and b_sigma that capture verifies against are produced the
    %     way psyrat_computevarcomp produces them: num2cell of the permuted
    %     extract (localStoredOut).
    %   - The wait tests use a REAL StanFit (constructed with no arguments)
    %     whose public 'processes' property holds
    %     tests/helpers/PsyRATFakeChainProcess objects, driven by the scripted
    %     clock in tests/helpers/PsyRATFakeWaitScript. fit.stop() and
    %     fit.block() are therefore MatlabStan's own code.
    %   - Chain-file headers are produced by MatlabStan's own reader
    %     (mstan.read_stan_csv) from the synthetic chain files, so the
    %     replaced-file check compares against exactly what MatlabStan keeps.
    %
    % Every test aims at a failure mode that would corrupt or lose a result:
    % a stored order that differs from the index, an inverted permutation, a
    % record applied to the wrong stratum, unequal or truncated chains treated
    % as complete, a capture that throws or edits existing fields, a changed
    % random stream, a lost earlier stratum, a replaced or misparsed chain
    % file, local paths in a shared result, a wait that hangs or kills a slow
    % but healthy chain.

    properties (Constant)
        CapEnv = 'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'
        RecordEnv = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'
        CaptureFields = sort({'draw_index','sampler_diag','r_occ','r_occ_reason', ...
            'joint_log_lik','joint_log_lik_reason','joint_log_lik_event', ...
            'joint_log_lik_event_reason','gamma_difftrt_design','gamma_difftrt_record'})
    end

    methods (TestMethodSetup)
        function isolateEnvironment(testCase)
            %Both environment variables change behavior, and a developer may
            %have either set. Clear them for every test and restore the
            %original values afterward, even when the test fails.
            names = {TestGammaDifftrtCapture.CapEnv, TestGammaDifftrtCapture.RecordEnv};
            for k = 1:numel(names)
                old = getenv(names{k});
                testCase.addTeardown(@() setenv(names{k}, old));
                setenv(names{k}, '');
            end
            %The bundled MatlabStan (mcmc, StanFit, +mstan). PsyRATTestBase
            %restores the path at teardown.
            addpath(genpath(fullfile(testCase.projectRoot(), 'bundled_dependents', ...
                'MatlabStan-2.15.1.0')));
        end
    end

    % =====================================================================
    % Draw index: verification against the stored draws
    % =====================================================================
    methods (Test)

        function testRoundTripScalarVectorAndMatrixParameters(testCase)
            %chainorder must give back each chain in iteration order, exactly,
            %for a scalar (lp__), a vector (sd_occ, draws-by-2) and a matrix
            %parameter (r_occ, draws-by-NOCC-by-2).
            [fit, chains, m] = localFit(testCase);
            perm = m.permute_index;
            inv = zeros(size(perm)); inv(perm) = 1:numel(perm);
            testCase.assertFalse(isequal(perm, inv), ['Fixture control: the ' ...
                'permutation must not be its own inverse, or a direction error ' ...
                'could pass unnoticed.']);

            out = localStoredOut(struct('x', {{1}}), fit, 1);
            out = psyrat_gamma_difftrt_capture(out, fit, 1);
            di = out.draw_index{1};
            testCase.verifyTrue(di.available, di.reason);
            testCase.verifyTrue(di.verified);
            testCase.verifyEqual(di.reason, '');
            testCase.verifyEqual(di.schema, 2);
            testCase.verifyEqual(di.stratum, 1);
            testCase.verifyEqual(di.nchains, 3);
            testCase.verifyEqual(di.niter, 7);
            testCase.verifyEqual(di.niter_expected, 7);
            testCase.verifyClass(di.perm, 'uint32');
            testCase.verifyTrue(iscolumn(di.perm));
            testCase.verifyEqual(double(di.perm), perm(:));
            testCase.verifyEqual(di.source, 'mcmc.permute_index');
            testCase.verifyEqual(di.order_tied_rows, [0 0 0]);
            testCase.verifyEqual(di.order_distinct_rows, 21);
            testCase.verifySize(di.fingerprint, [1 4]);

            binding = localBinding(out, 1);
            for name = {'lp__', 'sd_occ', 'r_occ'}
                stored = fit.extract('pars', name{1}).(name{1});
                [x, ok, why] = psyrat_gamma_difftrt_chainorder(stored, di, binding);
                testCase.assertTrue(ok, why);
                szc = size(chains{1}.(name{1}));
                testCase.verifyEqual(size(x, 1), 7);
                testCase.verifyEqual(size(x, 2), 3);
                for c = 1:3
                    got = reshape(x(:, c, :), szc);
                    testCase.verifyEqual(got, chains{c}.(name{1}), sprintf( ...
                        '%s chain %d must come back in iteration order.', name{1}, c));
                end
                %Negative control: the opposite direction (stored(perm,:))
                %must NOT reproduce the chains, so this test can detect it.
                flat = reshape(stored, size(stored, 1), []);
                wrong = flat(perm, :);
                right = reshape(cat(1, chains{1}.(name{1}), chains{2}.(name{1}), ...
                    chains{3}.(name{1})), size(stored, 1), []);
                testCase.verifyNotEqual(wrong, right);
            end
            x = psyrat_gamma_difftrt_chainorder(fit.extract('pars', 'r_occ').r_occ, di, binding);
            testCase.verifyEqual(size(x), [7 3 4 2]);
        end

        function testStoredOrderFromAnotherPermutationIsCaught(testCase)
            %M1: the check must compare perm with what was STORED, not with a
            %second read of the same getter. Here the real mcmc store and the
            %fit are not decoupled; only the stored b and b_sigma were ordered
            %by a different permutation (from another seed).
            [fit, chains, m] = localFit(testCase);
            n = 21;
            saved = rng;
            rng(4243, 'twister');
            other = randperm(n);
            rng(saved);
            testCase.assertFalse(isequal(other, m.permute_index), ...
                'Fixture control: the two permutations must differ.');
            out = localStoredOut(struct(), fit, 1, other);
            out = psyrat_gamma_difftrt_capture(out, fit, 1);
            di = out.draw_index{1};
            testCase.verifyFalse(di.verified);
            testCase.verifyFalse(di.available);
            testCase.verifySubstring(di.reason, 'stored_order_mismatch:b');
            testCase.verifySubstring(di.reason, 'stored_order_mismatch:b_sigma');
            [x, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'b', 1);
            testCase.verifyFalse(ok);
            testCase.verifyEmpty(x);
            testCase.verifyEqual(why, 'index_unavailable');
            testCase.verifyNotEmpty(chains);
        end

        function testStoredOrderFromTheInversePermutationIsCaught(testCase)
            %The classic direction error, made in the stored draws.
            [fit, ~, m] = localFit(testCase);
            perm = m.permute_index;
            inv = zeros(size(perm)); inv(perm) = 1:numel(perm);
            testCase.assertFalse(isequal(perm, inv));
            out = localStoredOut(struct(), fit, 1, inv);
            out = psyrat_gamma_difftrt_capture(out, fit, 1);
            di = out.draw_index{1};
            testCase.verifyFalse(di.verified);
            testCase.verifyFalse(di.available);
            testCase.verifySubstring(di.reason, 'stored_order_mismatch');
        end

        function testOnlyOneStoredFieldMisorderedIsCaught(testCase)
            %Both order fields are checked, not just the first.
            [fit, ~, m] = localFit(testCase);
            out = localStoredOut(struct(), fit, 1);
            perm = m.permute_index;
            inv = zeros(size(perm)); inv(perm) = 1:numel(perm);
            bad = localStoredOut(struct(), fit, 1, inv);
            out.b_sigma = bad.b_sigma;
            out = psyrat_gamma_difftrt_capture(out, fit, 1);
            di = out.draw_index{1};
            testCase.verifyFalse(di.verified);
            testCase.verifyEqual(di.reason, 'stored_order_mismatch:b_sigma');
        end

        function testAllTiedStoredRowsAreUninformative(testCase)
            %If every stored row has the same value, any permutation passes
            %the comparison, so it carries no evidence of order.
            fit = localFit(testCase, 'ConstantOrder', true);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            di = out.draw_index{1};
            testCase.verifyFalse(di.verified);
            testCase.verifyFalse(di.available);
            testCase.verifyEqual(di.reason, 'stored_order_uninformative');
            testCase.verifyEqual(di.order_tied_rows, [21 21 21]);
            testCase.verifyEqual(di.order_distinct_rows, 0);
        end

        function testAbsentOrMalformedStoredFieldsMakeTheIndexUnavailable(testCase)
            fit = localFit(testCase);
            good = localStoredOut(struct(), fit, 1);

            noB = rmfield(good, 'b');
            out = psyrat_gamma_difftrt_capture(noB, fit, 1);
            testCase.verifyFalse(out.draw_index{1}.available);
            testCase.verifySubstring(out.draw_index{1}.reason, 'stored_field_absent:b');

            charB = good; charB.b = {'x'};
            out = psyrat_gamma_difftrt_capture(charB, fit, 1);
            testCase.verifySubstring(out.draw_index{1}.reason, 'stored_field_malformed:b');

            shortB = good; shortB.b = {good.b{1}(1:end-1, :)};
            out = psyrat_gamma_difftrt_capture(shortB, fit, 1);
            testCase.verifyFalse(out.draw_index{1}.available);
            testCase.verifySubstring(out.draw_index{1}.reason, 'stored_field_malformed:b');
        end

        function testRoccAndJointLogLikAreStoredInStoredOrder(testCase)
            %The new draw fields must align row-for-row with every other
            %stored field, i.e. equal MatlabStan's permuted extract.
            fit = localFit(testCase);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyEqual(out.r_occ{1}, fit.extract('pars', 'r_occ').r_occ);
            testCase.verifyEqual(size(out.r_occ{1}), [21 4 2]);
            testCase.verifyEqual(out.r_occ_reason{1}, '');
            testCase.verifyEqual(out.joint_log_lik{1}, ...
                fit.extract('pars', 'joint_log_lik').joint_log_lik);
            testCase.verifyEqual(size(out.joint_log_lik{1}), [21 1]);
            testCase.verifyEqual(out.joint_log_lik_event{1}, ...
                fit.extract('pars', 'joint_log_lik_event').joint_log_lik_event);
            testCase.verifyEqual(size(out.joint_log_lik_event{1}), [21 2]);
            testCase.verifyEqual(out.joint_log_lik_reason{1}, '');
            testCase.verifyEqual(out.joint_log_lik_event_reason{1}, '');
            testCase.verifyFalse(localHasObject(out), ...
                'Captured records must be plain data (no handles or objects).');
        end

        function testProgramsWithoutJointLogLikRecordAbsence(testCase)
            fit = localFit(testCase, 'Drop', {'joint_log_lik', 'joint_log_lik_event'});
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyEmpty(out.joint_log_lik{1});
            testCase.verifyEqual(out.joint_log_lik_reason{1}, 'absent_in_program');
            testCase.verifyEmpty(out.joint_log_lik_event{1});
            testCase.verifyEqual(out.joint_log_lik_event_reason{1}, 'absent_in_program');
            testCase.verifyTrue(out.draw_index{1}.available);
            testCase.verifyNotEmpty(out.r_occ{1});
        end

        function testRoccWithWrongOccasionCountIsRejected(testCase)
            fit = localFit(testCase);
            m = fit.model;
            m.data.NOCC = 5;   %the draws were built with NOCC = 4
            fit.model = m;
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyEmpty(out.r_occ{1});
            testCase.verifyEqual(out.r_occ_reason{1}, 'unexpected_shape');
        end

        function testUnequalChainLengthsGiveUnavailableIndex(testCase)
            %A truncated chain (MatlabStan keeps it, mcmc.m:263-284) cannot be
            %placed in a rectangular iterations-by-chains array.
            fit = localFit(testCase, 'NIter', [7 6 7]);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            di = out.draw_index{1};
            testCase.verifyFalse(di.available);
            testCase.verifySubstring(di.reason, 'unequal_chain_lengths');
            testCase.verifyEqual(di.niter, [7 6 7]);
            sd = out.sampler_diag{1};
            testCase.verifyFalse(sd.available);
            testCase.verifyTrue(any(strcmp(sd.reasons, 'unequal_chain_lengths')));
            testCase.verifyEmpty(sd.divergent);

            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'b', 1);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'index_unavailable');

            %Even a record forged to look available is refused for a vector niter.
            forged = di; forged.available = true; forged.verified = true;
            [~, ok, why] = psyrat_gamma_difftrt_chainorder( ...
                fit.extract('pars', 'lp__').lp__, forged, localBinding(out, 1));
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'unequal_chain_lengths');
        end

        function testEquallyTruncatedChainsAreUnavailable(testCase)
            %All chains cut to the same length (for example by SIGTERM, exit
            %143, which StanFit loads as success): chain order is known, but a
            %truncated fit must not qualify.
            fit = localFit(testCase, 'NIter', 6);   %model asks for 7
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            di = out.draw_index{1};
            testCase.verifyTrue(di.verified, 'The order itself is still verifiable.');
            testCase.verifyFalse(di.available);
            testCase.verifyEqual(di.reason, 'truncated_chains');
            testCase.verifyEqual([di.niter di.niter_expected], [6 7]);
            sd = out.sampler_diag{1};
            testCase.verifyFalse(sd.available);
            testCase.verifyTrue(any(strcmp(sd.reasons, 'truncated_chains')));
        end

        function testUnknownExpectedLengthMakesTheIndexUnavailable(testCase)
            fit = localFit(testCase);
            m = fit.model;
            m.params.sample = rmfield(m.params.sample, 'num_samples');
            fit.model = m;
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyFalse(out.draw_index{1}.available);
            testCase.verifySubstring(out.draw_index{1}.reason, 'niter_expected_unknown');
        end

        function testMissingEnergyColumnVoidsSamplerDiagnosticsOnly(testCase)
            %energy__ is a sampler column, not an order field: the index is
            %verified from b and b_sigma, the diagnostics are unavailable.
            fit = localFit(testCase, 'Drop', {'energy__'});
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyTrue(out.draw_index{1}.available, out.draw_index{1}.reason);
            sd = out.sampler_diag{1};
            testCase.verifyFalse(sd.available);
            testCase.verifyTrue(any(strcmp(sd.reasons, 'missing_column:energy__')));
            testCase.verifyEmpty(sd.energy);
            testCase.verifyNotEmpty(sd.divergent, ...
                'Columns that are present are still recorded.');
        end

        function testLogDensityIsStoredInChainOrder(testCase)
            %sampler_diag.lp: lp__ as iterations by chains, each column one
            %chain in iteration order, for the gate's descriptive run-length
            %check. A run length counts consecutive equal values, so the
            %order within a chain is the whole point: the permuted (stored)
            %order must NOT be what is recorded.
            [fit, chains] = localFit(testCase);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifySize(sd.lp, [7 3]);
            testCase.verifyEqual(sd.lp, [chains{1}.lp__, chains{2}.lp__, chains{3}.lp__]);
            permuted = fit.extract('pars', 'lp__').lp__;
            testCase.verifyNotEqual(sd.lp, reshape(permuted, 7, 3), ...
                'Negative control: the stored (permuted) order is a different arrangement.');
            testCase.verifyClass(sd.lp, 'double');

            %Missing lp__: handled like any other sampler column.
            fit = localFit(testCase, 'Drop', {'lp__'});
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEmpty(sd.lp);
            testCase.verifyFalse(sd.available);
            testCase.verifyTrue(any(strcmp(sd.reasons, 'missing_column:lp__')));
            testCase.verifyNotEmpty(sd.energy, 'Columns that are present are still recorded.');
            testCase.verifyTrue(out.draw_index{1}.available, ...
                'lp__ is not an order field; the index does not depend on it.');

            %Unequal chain lengths: no rectangular array, as for the others.
            fit = localFit(testCase, 'NIter', [7 6 7]);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.verifyEmpty(out.sampler_diag{1}.lp);

            %Padding records carry the field too.
            gap = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 2), fit, 2);
            testCase.verifyTrue(isfield(gap.sampler_diag{1}, 'lp'));
            testCase.verifyEmpty(gap.sampler_diag{1}.lp);
        end
    end

    % =====================================================================
    % Chain order: binding and strictness
    % =====================================================================
    methods (Test)

        function testRecordIsBoundToItsStratum(testCase)
            %M2: a record from one stratum must not reorder another stratum's
            %array, even with the same draw count.
            [fitA, chainsA] = localFit(testCase, 'Seed', 4242);
            [fitB, chainsB] = localFit(testCase, 'Seed', 999, 'Offset', 50000);
            out = localStoredOut(struct(), fitA, 1);
            out = psyrat_gamma_difftrt_capture(out, fitA, 1);
            out = localStoredOut(out, fitB, 2);
            out = psyrat_gamma_difftrt_capture(out, fitB, 2);
            testCase.assertTrue(out.draw_index{1}.available && out.draw_index{2}.available);
            out.sd_occ = {num2cell(fitA.extract('pars', 'sd_occ').sd_occ), ...
                num2cell(fitB.extract('pars', 'sd_occ').sd_occ)};
            storedB = cell2mat(out.sd_occ{2});

            %The documented entry point works for each stratum.
            for s = 1:2
                [x, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'sd_occ', s);
                testCase.assertTrue(ok, why);
                ch = {chainsA, chainsB};
                for c = 1:3
                    testCase.verifyEqual(reshape(x(:, c, :), [7 2]), ch{s}{c}.sd_occ);
                end
            end

            %Low-level misuse.
            [~, ok, why] = psyrat_gamma_difftrt_chainorder(storedB, out.draw_index{1}, ...
                localBinding(out, 2));
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'stratum_mismatch');
            forged = struct('stratum', 1);
            forged.order_source = out.b{2};
            [~, ok, why] = psyrat_gamma_difftrt_chainorder(storedB, out.draw_index{1}, forged);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'fingerprint_mismatch');
            [~, ok, why] = psyrat_gamma_difftrt_chainorder(storedB, out.draw_index{1});
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'binding_missing');

            %A result whose strata were reordered or duplicated after capture.
            swapped = out;
            swapped.draw_index = out.draw_index([2 1]);
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(swapped, 'sd_occ', 2);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'stratum_mismatch');
            dup = out;
            for f = fieldnames(dup)'
                if iscell(dup.(f{1})); dup.(f{1}) = dup.(f{1})(:, [1 1]); end
            end
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(dup, 'sd_occ', 2);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'stratum_mismatch');
            %b replaced after capture.
            replaced = out;
            replaced.b{2} = out.b{1};
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(replaced, 'sd_occ', 2);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'fingerprint_mismatch');
        end

        function testLowLevelCallCannotTellWhereItsArrayCameFrom(testCase)
            %Documented limit: the binding ties a record to its stratum's b,
            %not to the array passed as STORED. Stratum 2's array with
            %stratum 1's record and stratum 1's b is ACCEPTED by the
            %low-level function and comes back in the wrong order. If this
            %test starts failing because the call is refused, the limit was
            %closed and the headers that document it must be updated.
            [fitA, chainsA] = localFit(testCase, 'Seed', 4242);
            [fitB, chainsB] = localFit(testCase, 'Seed', 999, 'Offset', 50000);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fitA, 1), fitA, 1);
            out = psyrat_gamma_difftrt_capture(localStoredOut(out, fitB, 2), fitB, 2);
            out.sd_occ = {num2cell(fitA.extract('pars', 'sd_occ').sd_occ), ...
                num2cell(fitB.extract('pars', 'sd_occ').sd_occ)};
            testCase.assertNotEqual(out.draw_index{1}.perm, out.draw_index{2}.perm, ...
                'Fixture control: the two strata must have different permutations.');

            [x, ok] = psyrat_gamma_difftrt_chainorder(cell2mat(out.sd_occ{2}), ...
                out.draw_index{1}, localBinding(out, 1));
            testCase.verifyTrue(ok, 'The low-level call cannot detect this misuse.');
            wrong = false;
            for c = 1:3
                wrong = wrong || ~isequal(reshape(x(:, c, :), [7 2]), chainsB{c}.sd_occ);
            end
            testCase.verifyTrue(wrong, 'The misused call must give the wrong chain order.');

            %The documented entry point takes the array, the record and b
            %from the same stratum, so the same request is answered correctly.
            [x, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'sd_occ', 2);
            testCase.assertTrue(ok, why);
            for c = 1:3
                testCase.verifyEqual(reshape(x(:, c, :), [7 2]), chainsB{c}.sd_occ);
            end
            testCase.verifyNotEmpty(chainsA);
        end

        function testFingerprintSeesOrderAndValues(testCase)
            fit = localFit(testCase);
            out = localStoredOut(struct(), fit, 1);
            B = cell2mat(out.b{1});
            [~, ~, ~, f0] = psyrat_gamma_difftrt_chainorder([], [], struct('stratum', 1, 'order_source', B));
            binding = struct('stratum', 1);
            binding.order_source = out.b{1};   %the num2cell form gives the same fingerprint
            [~, ~, ~, f1] = psyrat_gamma_difftrt_chainorder([], [], binding);
            testCase.verifyEqual(f1, f0);
            [~, ~, ~, f2] = psyrat_gamma_difftrt_chainorder([], [], ...
                struct('stratum', 1, 'order_source', B([2 1 3:end], :)));
            testCase.verifyNotEqual(f2, f0, 'Swapping two rows must change the fingerprint.');
            B2 = B; B2(5, 2) = B2(5, 2) + eps(B2(5, 2));
            [~, ~, ~, f3] = psyrat_gamma_difftrt_chainorder([], [], struct('stratum', 1, 'order_source', B2));
            testCase.verifyNotEqual(f3, f0, 'A one-ulp change must change the fingerprint.');
        end

        function testChainorderRefusesMalformedInput(testCase)
            fit = localFit(testCase);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            good = out.draw_index{1};
            bind = localBinding(out, 1);
            stored = fit.extract('pars', 'sd_occ').sd_occ;
            [~, ok] = psyrat_gamma_difftrt_chainorder(stored, good, bind);
            testCase.assertTrue(ok, 'Control: the unmodified record must be accepted.');

            cases = cell(0, 4);
            r = good; r.available = false;         cases(end+1, :) = {stored, r, bind, 'index_unavailable'};
            r = good; r.verified = false;          cases(end+1, :) = {stored, r, bind, 'index_unverified'};
            r = good; r.schema = 1;                cases(end+1, :) = {stored, r, bind, 'index_unknown_schema'};
            r = good; r.perm(2) = r.perm(1);       cases(end+1, :) = {stored, r, bind, 'perm_not_a_permutation'};
            r = good; r.perm = r.perm(1:end-1);    cases(end+1, :) = {stored, r, bind, 'perm_length_mismatch'};
            r = good; r = rmfield(r, 'perm');      cases(end+1, :) = {stored, r, bind, 'index_missing_field:perm'};
            r = good; r.nchains = 0;               cases(end+1, :) = {stored, r, bind, 'index_bad_nchains'};
            r = good; r.fingerprint = [];          cases(end+1, :) = {stored, r, bind, 'fingerprint_mismatch'};
            cases(end+1, :) = {stored(1:end-1, :), good, bind, 'stored_length_mismatch'};
            cases(end+1, :) = {num2cell(stored), good, bind, 'stored_not_numeric'};
            cases(end+1, :) = {stored, [], bind, 'index_not_struct'};
            cases(end+1, :) = {stored, [good good], bind, 'index_not_struct'};
            cases(end+1, :) = {stored, good, struct('stratum', 1), 'binding_missing'};
            cases(end+1, :) = {stored, good, 'b', 'binding_missing'};
            for k = 1:size(cases, 1)
                [x, ok, why] = psyrat_gamma_difftrt_chainorder(cases{k, 1}, cases{k, 2}, cases{k, 3});
                testCase.verifyFalse(ok, sprintf('case %d must be refused', k));
                testCase.verifyEmpty(x);
                testCase.verifyEqual(why, cases{k, 4}, sprintf('case %d reason', k));
            end
            %The wrapper's own refusals.
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'no_such_field', 1);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'field_absent:no_such_field');
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'b', 2);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'field_absent:draw_index');
            [~, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'b', 0);
            testCase.verifyFalse(ok);
            testCase.verifyEqual(why, 'bad_stratum');
        end
    end

    % =====================================================================
    % Sampler diagnostics, arguments, echo, timing
    % =====================================================================
    methods (Test)

        function testSamplerDiagnosticsAreChainOrderedAndArgsAreRead(testCase)
            [fit, chains] = localFit(testCase);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyTrue(sd.available, strjoin(sd.reasons, ';'));
            testCase.verifyEmpty(sd.reasons);
            testCase.verifyEqual(sd.nchains, 3);
            testCase.verifyEqual(sd.niter, 7);
            map = {'divergent', 'divergent__'; 'treedepth', 'treedepth__'; ...
                'energy', 'energy__'; 'n_leapfrog', 'n_leapfrog__'; ...
                'stepsize', 'stepsize__'; 'accept_stat', 'accept_stat__'; 'lp', 'lp__'};
            for k = 1:size(map, 1)
                expected = [chains{1}.(map{k, 2}), chains{2}.(map{k, 2}), chains{3}.(map{k, 2})];
                testCase.verifyEqual(sd.(map{k, 1}), expected, ...
                    sprintf('%s must be iterations-by-chains in chain order.', map{k, 1}));
            end
            %Built as 0.1*c in localFit; 0.1*3 is not the literal 0.3 in
            %floating point, so compare against the same expression.
            testCase.verifyEqual(sd.stepsize_adapted, 0.1 * (1:3));

            a = sd.args;
            testCase.verifyEqual(a.adapt_delta, 0.95);
            testCase.verifyEqual(a.max_treedepth, 12);
            testCase.verifyEqual(a.num_warmup, 5);
            testCase.verifyEqual(a.num_samples, 7);
            testCase.verifyEqual(a.thin, 1);
            testCase.verifyEqual(a.seed, 12345);
            testCase.verifyEqual(a.init, 0.1);
            testCase.verifyEqual(a.nchains, 3);
            testCase.verifyEqual(a.threads_per_chain_requested, 1);
            testCase.verifyEqual(a.metric, 'diag_e');
            testCase.verifyEmpty(a.num_threads);
            testCase.verifyEqual(sd.args_missing, {'num_threads'});

            e = sd.args_echo;
            testCase.verifyEqual(e.checked, true(1, 3));
            testCase.verifyEqual(e.chain_id, 1:3);
            testCase.verifyEmpty(e.mismatches);
            testCase.verifyEmpty(e.absent);

            d = out.gamma_difftrt_design{1};
            testCase.verifyTrue(d.available);
            testCase.verifyEqual([d.NSUB d.NOCC d.NOBS d.NOID], [5 4 40 20]);
        end

        function testArgumentEchoDisagreementIsRecorded(testCase)
            %CmdStan's echo says delta = 0.9 for chain 2 while MatlabStan
            %holds 0.95: recorded, informational, columns still available.
            fit = localFit(testCase);
            m = fit.Store;
            m.user_data{2} = localHeaderText(2, '0.9');
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEqual(sd.args_echo.mismatches, {'adapt_delta:chain2'});
            testCase.verifyTrue(any(strcmp(sd.reasons, 'sampler_args_echo_mismatch')));
            testCase.verifyTrue(sd.available);
        end

        function testMissingModelFieldsBecomeMissingMarkers(testCase)
            fit = localFit(testCase);
            m = fit.model;
            m.params.sample = rmfield(m.params.sample, 'adapt');
            m.data = rmfield(m.data, 'NOID');
            fit.model = m;
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEmpty(sd.args.adapt_delta);
            testCase.verifyTrue(ismember('adapt_delta', sd.args_missing));
            testCase.verifyTrue(sd.available, ...
                'A missing argument is recorded but does not void the columns.');
            d = out.gamma_difftrt_design{1};
            testCase.verifyFalse(d.available);
            testCase.verifyTrue(isnan(d.NOID));
            testCase.verifyEqual(d.missing, {'NOID'});
            testCase.verifyEqual(d.reason, 'missing:NOID');
        end

        function testElapsedTimeIsParsedFromTheChainFileTail(testCase)
            %Synthetic chain files ending in CmdStan's exact timing block
            %(see localTimingBlock for the source citation).
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            f1 = localWrite(folder, 'small.csv', ...
                [localCsvBody(5, 1) localTimingBlock('12.345', '67.89', '80.235', newline)]);
            %More than the 4096-byte tail window before the block, so the
            %seek-from-end path and the partial-first-line drop are exercised.
            f2 = localWrite(folder, 'large.csv', ...
                [localCsvBody(400, 2) localTimingBlock('1234.5', '4567.8', '5802.3', newline)]);
            f3 = localWrite(folder, 'scientific.csv', ...
                [localCsvBody(5, 3) localTimingBlock('1.23457e+06', '2', '1.23457e+06', newline)]);
            crlf = sprintf('\r\n');
            f4 = localWrite(folder, 'crlf.csv', ...
                [strrep(localCsvBody(5, 4), newline, crlf) ...
                localTimingBlock('0.116', '0.008', '0.124', crlf)]);
            info = dir(f2);
            testCase.assertGreaterThan(info.bytes, 3 * 4096, ...
                'Fixture control: the large file must exceed the tail window.');

            files = {f1, f2, f3, f4};
            fit = localFit(testCase, 'NChains', 4);
            fit.output_file = files;
            localHeadersFromFiles(fit, files);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEqual(sd.timing_reasons, {'', '', '', ''});
            testCase.verifyEqual(sd.warmup_seconds, [12.345 1234.5 1.23457e6 0.116]);
            testCase.verifyEqual(sd.sampling_seconds, [67.89 4567.8 2 0.008]);
            testCase.verifyEqual(sd.chain_files, ...
                {'small.csv', 'large.csv', 'scientific.csv', 'crlf.csv'}, ...
                'Only base names may be stored.');
            testCase.verifyEqual(sd.chain_file_bytes(2), info.bytes);
            testCase.verifyEqual(sd.args_echo.chain_id, 1:4);
            testCase.verifyTrue(sd.available);
            testCase.verifyEmpty(sd.reasons);
        end

        function testElapsedTimeFailuresAreNaNWithReasons(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            block = localTimingBlock('12.345', '67.89', '80.235', newline);
            cut = strfind(block, '(Sampling)');
            wcut = strfind(block, '(Warm-up)') + numel('(Warm-up)');   %just past ')', i.e. its newline
            files = cell(1, 6);
            expected = cell(1, 6);
            %1. truncated in the middle of the Sampling line, no newline
            files{1} = localWrite(folder, 'trunc_mid.csv', [localCsvBody(5, 1) block(1:cut(1) + 3)]);
            expected{1} = 'timing_block_incomplete';
            %2. truncated right after the Warm-up line
            files{2} = localWrite(folder, 'trunc_line.csv', [localCsvBody(5, 2) block(1:wcut)]);
            expected{2} = 'timing_block_incomplete';
            %3. killed mid-sampling: draws but no timing block
            files{3} = localWrite(folder, 'none.csv', localCsvBody(5, 3));
            expected{3} = 'timing_block_absent';
            %4. never written
            files{4} = fullfile(folder, 'missing.csv');
            expected{4} = 'chain_file_missing';
            %5. numbers that do not add up within six-digit rounding
            files{5} = localWrite(folder, 'mismatch.csv', ...
                [localCsvBody(5, 5) localTimingBlock('1', '2', '5', newline)]);
            expected{5} = 'timing_total_mismatch';
            %6. a data row after the block: not a CmdStan file tail
            files{6} = localWrite(folder, 'after.csv', ...
                [localCsvBody(5, 6) block '-7.1,1,1.02,1,1,0,8.2,0.4' newline]);
            expected{6} = 'content_after_timing_block';

            fit = localFit(testCase, 'NChains', numel(files));
            fit.output_file = files;
            localHeadersFromFiles(fit, files);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEqual(sd.timing_reasons, expected);
            testCase.verifyTrue(all(isnan(sd.warmup_seconds)));
            testCase.verifyTrue(all(isnan(sd.sampling_seconds)));
            testCase.verifyTrue(sd.available, ...
                'Timing problems are recorded but do not void the sampler columns.');
        end

        function testReplacedChainFileIsNotTrusted(testCase)
            %M3: another run wrote a complete chain file under the same name
            %after MatlabStan loaded ours. Its timing block is valid, so only
            %the header comparison can catch it.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            block = localTimingBlock('12.345', '67.89', '80.235', newline);
            f1 = localWrite(folder, 'output-1.csv', [localCsvBody(5, 1) block]);
            f2 = localWrite(folder, 'output-2.csv', [localCsvBody(5, 2) block]);
            fit = localFit(testCase, 'NChains', 2);
            fit.output_file = {f1, f2};
            localHeadersFromFiles(fit, {f1, f2});
            %Control: untouched files parse.
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            testCase.assertEqual(out.sampler_diag{1}.timing_reasons, {'', ''});

            localWrite(folder, 'output-1.csv', [localCsvBody(5, 1, '99999') block]);
            m = fit.Store;
            m.user_data = m.user_data(1);   %no header kept for chain 2
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            sd = out.sampler_diag{1};
            testCase.verifyEqual(sd.timing_reasons, {'chain_file_replaced', 'chain_header_unavailable'});
            testCase.verifyTrue(all(isnan([sd.warmup_seconds sd.sampling_seconds])));
        end

        function testNoLocalPathsUnderTheCapturedFields(testCase)
            %Saved results are shared and diffed: no absolute path, home
            %folder or temporary folder may appear in any captured char value.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            f1 = localWrite(folder, 'output-1.csv', ...
                [localCsvBody(5, 1) localTimingBlock('1', '2', '3', newline)]);
            setenv(TestGammaDifftrtCapture.RecordEnv, folder);   %restored by setup teardown
            fit = localFit(testCase, 'NChains', 3);
            fit.output_file = {f1, fullfile(folder, 'output-2.csv'), fullfile(folder, 'output-3.csv')};
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit, 1), fit, 1);
            %Also a failing fit, whose error text lands in 'detail' fields.
            %Its CmdStan folder is outside the home folder (a temporary
            %folder), and its error text carries every path form the
            %sanitizer must handle.
            tmp2 = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cmdstanDir = tmp2.Folder;
            home = getenv('HOME');
            tdir = strip(tempdir, 'right', filesep);
            forms = { ...
                [upper(cmdstanDir) filesep 'output-1.csv'], ...            %chain folder, case changed
                ['/private' fullfile(tdir, 'psyrat_x', 'y.csv')], ...      %macOS resolved tempdir
                fullfile(upper(home), 'Desktop', 'PsyRAT_CmdStan', 'output-2.csv'), ... %home, case changed
                fullfile(pwd, 'PsyRAT_CmdStan', 'output-3.csv'), ...       %current-folder fallback
                '/opt/cmdstan/runs/output-4.csv', ...                      %unknown POSIX folder
                'C:\Users\Someone\CmdStan\output-5.csv', ...               %Windows drive path
                '\\server\share\cmdstan\output-6.csv'};                    %UNC path
            bad = localFit(testCase);
            bad.Fail = {'extract', 'model'};
            bad.FailMessage = ['Could not read ' strjoin(forms, ' ; ')];
            bad.output_file = {fullfile(cmdstanDir, 'output-1.csv'), ...
                fullfile(cmdstanDir, 'output-2.csv'), fullfile(cmdstanDir, 'output-3.csv')};
            out = psyrat_gamma_difftrt_capture(localStoredOut(out, fit, 2), bad, 2);
            testCase.assertTrue(out.gamma_difftrt_record{1}.written, ...
                'Control: the recording hook must have run.');
            detail = out.draw_index{2}.detail;
            testCase.assertSubstring(detail, 'Could not read', ...
                'Control: the injected text must reach the detail field.');
            %Base names survive, so the text is still useful.
            for k = 1:6
                testCase.verifySubstring(detail, sprintf('output-%d.csv', k));
            end
            testCase.verifySubstring(detail, '<chain_dir>');
            testCase.verifySubstring(out.sampler_diag{2}.detail, 'Could not read');

            values = {};
            for f = TestGammaDifftrtCapture.CaptureFields
                values = [values, localCollectChars(out.(f{1}))]; %#ok<AGROW>
            end
            testCase.assertNotEmpty(values);
            roots = {folder, cmdstanDir, tdir, ['/private' tdir], '/opt/cmdstan', ...
                'C:\Users', '\\server'};
            if numel(home) > 1
                roots{end+1} = home;
            end
            if numel(pwd) > 1
                roots{end+1} = pwd;
            end
            for k = 1:numel(values)
                v = values{k};
                for r = 1:numel(roots)
                    testCase.verifyFalse(contains(v, roots{r}, 'IgnoreCase', true), sprintf( ...
                        'Captured value "%s" contains the local path %s.', v, roots{r}));
                end
                testCase.verifyEmpty(regexp(v, '(?<![\w.~<>\-])/[^\s/]+/', 'once'), ...
                    sprintf('Captured value "%s" still holds an absolute POSIX path.', v));
                testCase.verifyEmpty(regexp(v, '[A-Za-z]:[\\/]', 'once'), ...
                    sprintf('Captured value "%s" still holds a Windows drive path.', v));
                testCase.verifyFalse(contains(v, '\\'), ...
                    sprintf('Captured value "%s" still holds a UNC path.', v));
            end
            names = [out.sampler_diag{1}.chain_files, {out.gamma_difftrt_record{1}.file}];
            for k = 1:numel(names)
                testCase.verifyFalse(contains(names{k}, filesep), names{k});
            end
        end
    end

    % =====================================================================
    % Fail-soft, read-only, random stream, appending
    % =====================================================================
    methods (Test)

        function testCaptureNeverThrowsAndLeavesExistingFieldsIdentical(testCase)
            out0 = localExistingOut();
            fit = PsyRATFakeGammaFit();
            fit.Fail = {'sim', 'extract', 'model', 'output_file'};
            out1 = psyrat_gamma_difftrt_capture(out0, fit, 1);

            localVerifyPreserved(testCase, out0, out1);
            testCase.verifyEqual(sort(setdiff(fieldnames(out1), fieldnames(out0)))', ...
                TestGammaDifftrtCapture.CaptureFields, ...
                'Capture may add exactly its documented fields and nothing else.');
            di = out1.draw_index{1};
            testCase.verifyFalse(di.available);
            testCase.verifyTrue(startsWith(di.reason, 'sim_unavailable'), di.reason);
            testCase.verifyFalse(out1.sampler_diag{1}.available);
            testCase.verifyFalse(out1.gamma_difftrt_design{1}.available);
            testCase.verifyTrue(startsWith(out1.gamma_difftrt_design{1}.reason, ...
                'model_unavailable'));
            testCase.verifyEqual(out1.r_occ_reason{1}, 'names_unavailable');
            testCase.verifyEmpty(out1.r_occ{1});

            %Things that are not fits at all.
            for bad = {[], struct(), 'not a fit', 42}
                outb = psyrat_gamma_difftrt_capture(out0, bad{1}, 1);
                localVerifyPreserved(testCase, out0, outb);
                testCase.verifyFalse(outb.draw_index{1}.available);
            end
            %No arguments at all: a warning and an empty result, no error.
            none = testCase.verifyWarning(@() psyrat_gamma_difftrt_capture(), ...
                'psyrat:gammaDiffTrt:captureBadIndex');
            testCase.verifyEmpty(none);
        end

        function testHappyPathAlsoLeavesExistingFieldsIdentical(testCase)
            fit = localFit(testCase);
            out0 = localStoredOut(localExistingOut(), fit, 1);
            out1 = psyrat_gamma_difftrt_capture(out0, fit, 1);
            localVerifyPreserved(testCase, out0, out1);
            testCase.verifyTrue(out1.draw_index{1}.available);
        end

        function testCaptureRestoresTheRandomStream(testCase)
            %Happy path through the real mcmc.permute_index.
            fit = localFit(testCase);
            out0 = localStoredOut(struct(), fit, 1);
            rng(7, 'twister');
            before = rng;
            psyrat_gamma_difftrt_capture(out0, fit, 1);
            testCase.verifyEqual(rng, before);

            %Error paths: the failing member advances the stream first.
            probe = PsyRATFakeGammaFit();
            probe.Fail = {'sim'};
            probe.ConsumeRng = true;
            rng(7, 'twister');
            s0 = rng;
            try
                probe.sim; %#ok<VUNUS>
            catch
            end
            testCase.assertNotEqual(rng, s0, ['Control: the double must really ' ...
                'consume random numbers, or this test could not fail.']);

            for member = {'sim', 'extract', 'model', 'output_file'}
                f = localFit(testCase);
                o = localStoredOut(struct(), f, 1);
                f.Fail = member;
                f.ConsumeRng = true;
                rng(11, 'twister');
                before = rng;
                psyrat_gamma_difftrt_capture(o, f, 1);
                testCase.verifyEqual(rng, before, sprintf( ...
                    'The stream changed after an error in fit.%s.', member{1}));
            end
        end

        function testAppendingPreservesEarlierStrataAndPadsGaps(testCase)
            fit1 = localFit(testCase, 'Seed', 4242);
            fit2 = localFit(testCase, 'Seed', 999);
            out = psyrat_gamma_difftrt_capture(localStoredOut(struct('x', {{1, 2}}), fit1, 1), fit1, 1);
            first = out;

            out = psyrat_gamma_difftrt_capture(localStoredOut(out, fit2, 2), fit2, 2);
            for f = TestGammaDifftrtCapture.CaptureFields
                testCase.verifyEqual(size(out.(f{1})), [1 2], f{1});
                testCase.verifyTrue(isequaln(out.(f{1}){1}, first.(f{1}){1}), ...
                    sprintf('Stratum 1 of %s must be unchanged by stratum 2.', f{1}));
            end
            testCase.verifyTrue(out.draw_index{2}.available);
            testCase.verifyEqual(out.draw_index{2}.stratum, 2);
            testCase.verifyNotEqual(out.draw_index{2}.perm, out.draw_index{1}.perm);

            %Stratum 3 directly after stratum 1: stratum 2 is padded.
            gap = psyrat_gamma_difftrt_capture(localStoredOut(first, fit2, 3), fit2, 3);
            for f = TestGammaDifftrtCapture.CaptureFields
                testCase.verifyEqual(size(gap.(f{1})), [1 3], f{1});
            end
            testCase.verifyFalse(gap.draw_index{2}.available);
            testCase.verifyEqual(gap.draw_index{2}.reason, 'not_captured');
            testCase.verifyEqual(gap.draw_index{2}.stratum, 2);
            testCase.verifyEqual(gap.sampler_diag{2}.reasons, {'not_captured'});
            testCase.verifyEmpty(gap.r_occ{2});
            testCase.verifyEqual(gap.r_occ_reason{2}, 'not_captured');
            testCase.verifyEqual(gap.joint_log_lik_reason{2}, 'not_captured');
            testCase.verifyEqual(gap.gamma_difftrt_design{2}.reason, 'not_captured');
            testCase.verifyTrue(gap.draw_index{3}.available);
            testCase.verifyTrue(isequaln(gap.draw_index{1}, first.draw_index{1}));

            %Starting at stratum 2 on a result with no capture fields.
            late = psyrat_gamma_difftrt_capture(localStoredOut(struct(), fit1, 2), fit1, 2);
            testCase.verifyEqual(late.draw_index{1}.reason, 'not_captured');
            testCase.verifyTrue(late.draw_index{2}.available);
        end

        function testInvalidIndexAndFieldConflictsLeaveOutAlone(testCase)
            fit = localFit(testCase);
            out0 = localStoredOut(localExistingOut(), fit, 1);
            outz = testCase.verifyWarning(@() psyrat_gamma_difftrt_capture(out0, fit, 0), ...
                'psyrat:gammaDiffTrt:captureBadIndex');
            testCase.verifyTrue(isequaln(outz, out0));

            %A pre-existing non-cell field with a capture name is not touched.
            clash = out0;
            clash.draw_index = 5;
            outc = testCase.verifyWarning(@() psyrat_gamma_difftrt_capture(clash, fit, 1), ...
                'psyrat:gammaDiffTrt:captureFieldConflict');
            testCase.verifyEqual(outc.draw_index, 5);
            testCase.verifyTrue(outc.sampler_diag{1}.available);
        end
    end

    % =====================================================================
    % Recording hook
    % =====================================================================
    methods (Test)

        function testRecordingHookWritesOneFilePerCall(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            setenv(TestGammaDifftrtCapture.RecordEnv, folder);   %restored by setup teardown
            fit = localFit(testCase);
            base = localStoredOut(struct(), fit, 1);

            out = psyrat_gamma_difftrt_capture(base, fit, 1);
            r = out.gamma_difftrt_record{1};
            testCase.verifyTrue(r.requested);
            testCase.verifyTrue(r.written, r.reason);
            testCase.verifyFalse(contains(r.file, filesep), 'REL.out keeps the base name only.');
            testCase.verifyEqual(numel(dir(fullfile(folder, '*.mat'))), 1);
            S = load(fullfile(folder, r.file));
            testCase.verifyEqual(S.stan_data, fit.model.data);
            testCase.verifyEqual(S.cmdstan_params, fit.model.params);
            testCase.verifyEqual(S.sampler_args.adapt_delta, 0.95);
            testCase.verifyEqual(S.record_info.stratum, 1);

            %A refit of the same stratum and the next stratum each add a file.
            out = psyrat_gamma_difftrt_capture(out, fit, 1);
            out = psyrat_gamma_difftrt_capture(localStoredOut(out, fit, 2), fit, 2);
            listing = dir(fullfile(folder, '*.mat'));
            testCase.verifyEqual(numel(listing), 3);
            testCase.verifyEqual(numel(unique({listing.name})), 3);
            testCase.verifyTrue(out.gamma_difftrt_record{2}.written);
            testCase.verifySubstring(out.gamma_difftrt_record{2}.file, 'stratum002');
        end

        function testRecordingHookWithAbsentDirectoryDoesNotThrow(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            missing = fullfile(folder, 'does_not_exist');
            setenv(TestGammaDifftrtCapture.RecordEnv, missing);
            fit = localFit(testCase);
            base = localStoredOut(struct(), fit, 1);
            out = psyrat_gamma_difftrt_capture(base, fit, 1);
            r = out.gamma_difftrt_record{1};
            testCase.verifyTrue(r.requested);
            testCase.verifyFalse(r.written);
            testCase.verifyEqual(r.reason, 'directory_missing');
            testCase.verifyFalse(isfolder(missing));
            testCase.verifyTrue(out.draw_index{1}.available, ...
                'The run continues normally.');

            setenv(TestGammaDifftrtCapture.RecordEnv, '');
            out = psyrat_gamma_difftrt_capture(base, fit, 1);
            testCase.verifyFalse(out.gamma_difftrt_record{1}.requested);
            testCase.verifyEqual(out.gamma_difftrt_record{1}.reason, 'not_requested');
        end
    end

    % =====================================================================
    % Bounded wait
    % =====================================================================
    methods (Test)

        function testWaitReturnsWhenAllChainsLoad(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 3);
            script.at(2, 'exit', 1, 0); script.at(2, 'load', 1);
            script.at(3, 'exit', 2, 0); script.at(4, 'load', 2);
            script.at(5, 'exit', 3, 0); script.at(5, 'load', 3);
            psyrat_gamma_difftrt_wait(fit, opts);
            testCase.verifyEqual(script.T, 5, ...
                'The wait must return on the first pass after the last load.');
            testCase.verifyEqual([procs.StopCalls], [0 0 0], ...
                'A healthy fit must not be stopped.');
            %block() tests the same condition, so it must now return at once.
            testCase.assertEqual(sum(fit.loaded, 'omitnan'), numel(fit.loaded));
            fit.block();
        end

        function testWaitReturnsAtOnceWhenAlreadyLoaded(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 2);
            script.MaxTicks = 0;   %any sleep raises PsyRATFakeWaitScript:runaway
            fit.loaded = [1 1];
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.verifyEmpty(err, 'An already loaded fit must return without sleeping.');
            testCase.verifyEqual(script.Ticks, 0);
            testCase.verifyEqual([procs.StopCalls], [0 0]);
            testCase.assertEqual(sum(fit.loaded, 'omitnan'), numel(fit.loaded));
            fit.block();
        end

        function testClockIsReadBeforeLoadedFlags(testCase)
            %A long chain-load callback completes during the clock read: the
            %clock jumps by 1000 s and chain 2 becomes loaded at that moment.
            %Clock first, then loaded: the same pass sees chain 2 loaded and
            %returns with 2 sleeps. Loaded first: the pass sees chain 2
            %unloaded with 1000 s elapsed, and only the fresh re-read before
            %raising prevents a false chainFailed, at the cost of one more
            %sleep (3). The sleep count therefore pins the order.
            [fit, procs, script, opts] = localWaitFit(testCase, 2);   %grace 3 s
            script.at(1, 'exit', 1, 0); script.at(1, 'load', 1);
            script.at(1, 'exit', 2, 0);
            script.onClockRead(3, 1000, 2);
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.verifyEmpty(err);
            testCase.verifyEqual(script.Ticks, 2);
            testCase.verifyEqual([procs.StopCalls], [0 0]);
        end

        function testExitCodeOneRaisesChainFailed(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 3);
            script.at(2, 'exit', 2, 1, {'Iteration:  100 / 3000 [  3%]  (Warmup)', ...
                'Exception: gamma_lpdf: Shape parameter is inf'});
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.assertNotEmpty(err, 'A chain exiting with code 1 must raise.');
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:chainFailed');
            testCase.verifySubstring(err.message, 'chain 2');
            testCase.verifySubstring(err.message, 'exited with code 1');
            testCase.verifySubstring(err.message, 'Shape parameter is inf');
            testCase.verifyEqual(script.T, 2, 'The failure must be raised at once.');
            testCase.verifyTrue(all([procs.StopCalls] >= 1), ...
                'Every chain process must be stopped before raising.');
            testCase.verifyFalse(any([procs.running]));
        end

        function testExitCode137RaisesChainFailed(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 2);
            script.at(1, 'exit', 1, 137, {'Iteration: 900 / 3000'});
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:chainFailed');
            testCase.verifySubstring(err.message, 'chain 1');
            testCase.verifySubstring(err.message, '137');
            testCase.verifySubstring(err.message, 'SIGKILL');
            testCase.verifyTrue(all([procs.StopCalls] >= 1));
        end

        function testTheWaitAcceptsZeroAnd143AndBlockRefuses143(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 2);
            script.at(1, 'exit', 1, 0);
            script.at(1, 'exit', 2, 143);
            script.at(2, 'load', 1);
            script.at(2, 'load', 2);
            psyrat_gamma_difftrt_wait(fit, opts);
            testCase.verifyEqual(script.T, 2);
            testCase.verifyEqual([procs.StopCalls], [0 0]);
            %fit.block(), which comes next, refuses the partial draws of a chain
            %that was ended from outside (G211).
            fit.output_file = {procs.id};
            testCase.verifyError(@() fit.block(), 'StanFit:chainFailed');
        end

        function testStoppedButNeverLoadedRaisesAfterGrace(testCase)
            %Exit 0 but the load callback failed: the chain never loads.
            [fit, procs, script, opts] = localWaitFit(testCase, 2);   %grace 3 s
            script.at(1, 'exit', 1, 0); script.at(1, 'load', 1);
            script.at(1, 'exit', 2, 0);                               %never loads
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:chainFailed');
            testCase.verifySubstring(err.message, 'chain 2');
            testCase.verifySubstring(err.message, 'not loaded within 3 s');
            %First seen stopped at t = 1; raised on the first pass with
            %elapsed > 3, i.e. t = 5. Not earlier: the grace must be honored.
            testCase.verifyEqual(script.T, 5);
            %Both processes had already exited, so StanFit.stop() finds none
            %running and (correctly) does not call stop (StanFit.m:112-116).
            testCase.verifyFalse(any([procs.running]));
        end

        function testGraceRestartsWhenTheLoadedCountChanges(testCase)
            %Chain 1 exits at t = 1 but its (slow) load lands at t = 6, while
            %chains 2 and 3 load at t = 3 and t = 5. With a 2.5 s grace and no
            %restart, chain 1 would be declared dead at t = 4; because loading
            %is visibly progressing, the restart must keep the healthy fit.
            [fit, procs, script, opts] = localWaitFit(testCase, 3);
            opts.grace_seconds = 2.5;
            script.at(1, 'exit', 1, 0);
            script.at(3, 'exit', 2, 0); script.at(3, 'load', 2);
            script.at(5, 'exit', 3, 0); script.at(5, 'load', 3);
            script.at(6, 'load', 1);
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.verifyEmpty(err, 'A slow but healthy chain must not be killed.');
            testCase.verifyEqual(script.T, 6);
            testCase.verifyEqual([procs.StopCalls], [0 0 0]);
        end

        function testWallCapRaises(testCase)
            [fit, procs, script, opts] = localWaitFit(testCase, 2);
            setenv(TestGammaDifftrtCapture.CapEnv, '4');   %restored by setup teardown
            script.at(2, 'load', 1);                       %chain 2 runs forever
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:wallCap');
            testCase.verifySubstring(err.message, 'wall-clock cap of 4 s');
            testCase.verifySubstring(err.message, 'Chain 2: still running');
            testCase.verifyEqual(script.T, 5, 'Raised on the first pass past the cap.');
            testCase.verifyTrue(all([procs.StopCalls] >= 1));
        end

        function testInvalidWallCapValuesAreRejected(testCase)
            for value = {'abc', '0', '-5', 'Inf', 'NaN', '1+2i'}
                [fit, procs, script, opts] = localWaitFit(testCase, 2);
                script.MaxTicks = 0;
                fit.loaded = [1 1];   %even a finished fit: the setting is wrong
                setenv(TestGammaDifftrtCapture.CapEnv, value{1});
                err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
                testCase.assertNotEmpty(err, sprintf('cap ''%s'' must be rejected', value{1}));
                testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:badWallCap', value{1});
                testCase.verifyTrue(all([procs.StopCalls] >= 1), value{1});
            end
            %Valid and empty values pass.
            for value = {' 2.5 ', '', '   '}
                [fit, ~, script, opts] = localWaitFit(testCase, 2);
                script.MaxTicks = 0;
                fit.loaded = [1 1];
                setenv(TestGammaDifftrtCapture.CapEnv, value{1});
                testCase.verifyEmpty(localCatch(@() psyrat_gamma_difftrt_wait(fit, opts)), ...
                    sprintf('cap ''%s'' must be accepted', value{1}));
            end
        end

        function testWaitIgnoresAnythingThatIsNotAStanFitWithProcesses(testCase)
            setenv(TestGammaDifftrtCapture.CapEnv, 'abc');   %not even read
            opts = struct('sleep_fcn', @() error('test:slept', 'must not sleep'));
            procs = PsyRATFakeChainProcess.make(2);
            notfit = struct('processes', procs, 'loaded', [NaN NaN]);
            testCase.verifyEmpty(localCatch(@() psyrat_gamma_difftrt_wait(notfit, opts)));
            testCase.verifyEmpty(localCatch(@() psyrat_gamma_difftrt_wait([], opts)));
            saved = rng;
            bare = StanFit();   %no processes, like a fit that never launched
            rng(saved);
            testCase.verifyEmpty(localCatch(@() psyrat_gamma_difftrt_wait(bare, opts)));
            testCase.verifyEqual([procs.StopCalls], [0 0]);
        end

        function testInvalidGraceOptionIsRejected(testCase)
            [fit, ~, ~, opts] = localWaitFit(testCase, 2);
            opts.grace_seconds = -1;
            err = localCatch(@() psyrat_gamma_difftrt_wait(fit, opts));
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:badOption');
        end
    end
end

% =========================================================================
% Local helpers
% =========================================================================

function [fit, chains, m] = localFit(~, varargin)
%LOCALFIT A fit double whose draws live in a real MatlabStan mcmc store.
% Options: 'NChains' (3), 'NIter' (7, scalar or per-chain vector), 'Seed'
% (4242), 'NOcc' (4), 'Drop' (names to leave out of every chain),
% 'ConstantOrder' (false: b and b_sigma identical in every row), 'Offset'
% (0, added to b so two fits can hold different values).
% Values are chain-specific and distinct, so no permutation error can pass
% by coincidence. The model asks for 7 draws per chain. Each chain's header
% (sim.user_data) echoes the model's arguments, as CmdStan's does.
p = inputParser;
p.addParameter('NChains', 3);
p.addParameter('NIter', 7);
p.addParameter('Seed', 4242);
p.addParameter('NOcc', 4);
p.addParameter('Drop', {});
p.addParameter('ConstantOrder', false);
p.addParameter('Offset', 0);
p.parse(varargin{:});
C = p.Results.NChains;
niter = p.Results.NIter;
if isscalar(niter)
    niter = repmat(niter, 1, C);
end
nocc = p.Results.NOcc;

chains = cell(1, C);
for c = 1:C
    n = niter(c);
    t = (1:n)';
    s = struct();
    if p.Results.ConstantOrder
        s.b = repmat([1 2], n, 1);
        s.b_sigma = repmat([3 4], n, 1);
    else
        s.b = [100 * c + t + 0.125, -(100 * c + t) - 0.375] + p.Results.Offset;
        s.b_sigma = [0.5 * c + t / 1000, -0.5 * c - t / 1000];
    end
    s.lp__ = -(1000 * c + t) - 0.5;
    s.accept_stat__ = 0.80 + 0.01 * t + 0.001 * c;
    s.stepsize__ = repmat(0.1 * c, n, 1);
    s.treedepth__ = mod(t + c, 5) + 1;
    s.n_leapfrog__ = 2 .^ (mod(t + c, 5) + 1) - 1;
    s.divergent__ = double(t == c);
    s.energy__ = 5000 + 100 * c + t + 0.25;
    s.sd_occ = [1000 * c + t, 1000 * c + t + 0.5];
    s.r_occ = reshape(1e5 * c + (1:(n * nocc * 2)), n, nocc, 2);
    s.joint_log_lik = -2000 - 100 * c - t;
    s.joint_log_lik_event = [s.joint_log_lik / 2, s.joint_log_lik / 2 - 1];
    for d = p.Results.Drop
        s = rmfield(s, d{1});
    end
    chains{c} = s;
end
m = localStore(chains, p.Results.Seed);
m.user_data = arrayfun(@(c) localHeaderText(c, '0.95'), 1:C, 'UniformOutput', false);

fit = PsyRATFakeGammaFit();
fit.Store = m;
params = struct();
params.sample = struct('num_samples', 7, 'num_warmup', 5, 'thin', 1, ...
    'adapt', struct('delta', 0.95), ...
    'hmc', struct('nuts', struct('max_depth', 12), 'metric', 'diag_e'));
params.random = struct('seed', 12345);
params.data = struct('file', 'temp.data.R');
data = struct('NOBS', 40, 'NSUB', 5, 'NOCC', nocc, 'NOID', 5 * nocc, ...
    'meas', (1:40)');
fit.model = struct('params', params, 'init', 0.1, 'chains', C, ...
    'threads_per_chain', 1, 'data', data);
end

function m = localStore(chains, seed)
%A real mcmc store, populated as TestMatlabStanExtractBound does
%(append_helper with an empty store installs the whole struct array).
%mcmc(seed) calls rng(seed) and does not restore the stream
%(mcmc.m:86-103), so the caller's stream is saved and restored here.
saved = rng;
restore = onCleanup(@() rng(saved));
m = mcmc(seed);
m.append_helper('samples', [chains{:}], 1);
clear restore;
end

function out = localStoredOut(out, fit, i, perm)
%What psyrat_computevarcomp stores before capture runs (cases 15 and 16):
%REL.out.b(:,end+1) = {num2cell(fit.extract('pars','b').b)}, and the same
%for b_sigma, here placed at stratum i. With PERM, the stored rows are
%instead concat(PERM,:) built from the non-permuted per-chain draws, i.e.
%the draws stored in some other order.
for f = {'b', 'b_sigma'}
    if nargin < 4
        v = fit.extract('pars', f{1}).(f{1});
    else
        per = fit.extract('pars', f{1}, 'permuted', false);
        concat = cat(1, per.(f{1}));
        v = concat(perm, :);
    end
    if ~isfield(out, f{1})
        out.(f{1}) = {};
    end
    out.(f{1}){1, i} = num2cell(v);
end
end

function b = localBinding(out, s)
b = struct('stratum', s);
b.order_source = out.b{s};
end

function [fit, procs, script, opts] = localWaitFit(~, C)
%A real StanFit (no CmdStan: constructed with no arguments) whose public
%processes and loaded properties are set to C fake running chains.
saved = rng;
fit = StanFit();
rng(saved);
procs = PsyRATFakeChainProcess.make(C);
fit.processes = procs;
fit.loaded = nan(1, C);
fit.output_file = arrayfun(@(k) sprintf('output-%d.csv', k), 1:C, ...
    'UniformOutput', false);
script = PsyRATFakeWaitScript(fit, procs);
opts = struct('grace_seconds', 3, ...
    'sleep_fcn', @() script.tick(), ...
    'now_fcn', @() script.clockSeconds());
end

function err = localCatch(fn)
%Run fn and return the MException it raised, or [] if none.
err = [];
try
    fn();
catch err
end
end

function out0 = localExistingOut()
%A REL.out-like struct with the shapes the existing extraction stores.
out0 = struct();
out0.b = {num2cell(reshape(1:6, 3, 2))};
out0.sd_occ = {num2cell([0.5; NaN; 1.5])};
out0.nocc = 4;
out0.ntrials = [12 NaN];
out0.elabels = {'A'; 'B'};
out0.conv = struct('data', {{{'name', 'n_eff', 'r_hat'}}});
out0.gamma_difftrt_target = struct('kind', 'reference', 'value', NaN);
end

function localVerifyPreserved(testCase, out0, out1)
%Every pre-existing field must be bit-identical (NaN-aware).
f0 = fieldnames(out0);
for k = 1:numel(f0)
    testCase.verifyTrue(isfield(out1, f0{k}), f0{k});
    if isfield(out1, f0{k})
        testCase.verifyTrue(isequaln(out1.(f0{k}), out0.(f0{k})), ...
            sprintf('Existing field %s was modified.', f0{k}));
    end
end
end

function tf = localHasObject(v)
%True if v contains any object or function handle anywhere.
if isobject(v) || isa(v, 'function_handle') || isjava(v)
    tf = true;
elseif isstruct(v)
    tf = false;
    f = fieldnames(v);
    for e = 1:numel(v)
        for k = 1:numel(f)
            if localHasObject(v(e).(f{k}))
                tf = true;
                return;
            end
        end
    end
elseif iscell(v)
    tf = any(cellfun(@localHasObject, v(:)));
else
    tf = false;
end
end

function c = localCollectChars(v)
%Every char value anywhere inside v, as a cell row.
c = {};
if ischar(v)
    c = {v};
elseif isstruct(v)
    f = fieldnames(v);
    for e = 1:numel(v)
        for k = 1:numel(f)
            c = [c, localCollectChars(v(e).(f{k}))]; %#ok<AGROW>
        end
    end
elseif iscell(v)
    for k = 1:numel(v)
        c = [c, localCollectChars(v{k})]; %#ok<AGROW>
    end
end
end

function [comments, post] = localHeaderLines(c, delta, seed)
%A CmdStan chain header in the 2.36-2.38 echo format (compare CmdStan
%2.38.0 src/test/interface/example_output/div_output_1.csv): the argument
%echo as '# key = value' comment lines, then (after the column-name row)
%the four adaptation lines read_stan_csv keeps. Values echo localFit's model.
if nargin < 3
    seed = '12345';
end
comments = {'# stan_version_major = 2', '# stan_version_minor = 38', ...
    '# stan_version_patch = 0', '# model = gamma_difftrt_model', ...
    '# method = sample (Default)', '#   sample', '#     num_samples = 7', ...
    '#     num_warmup = 5', '#     save_warmup = false (Default)', ...
    '#     thin = 1 (Default)', '#     adapt', '#       engaged = true (Default)', ...
    ['#       delta = ' delta], '#     algorithm = hmc (Default)', '#       hmc', ...
    '#         engine = nuts (Default)', '#           nuts', ...
    '#             max_depth = 12', '#         metric = diag_e (Default)', ...
    '#         stepsize = 1 (Default)', sprintf('# id = %d', c), '# data', ...
    '#   file = temp.data.R', '# init = 0.1', '# random', ['#   seed = ' seed], ...
    '# output', sprintf('#   file = output-%d.csv', c), '# num_threads = 1 (Default)'};
post = {'# Adaptation terminated', '# Step size = 0.514', ...
    '# Diagonal elements of inverse mass matrix:', '# 0.507'};
end

function text = localHeaderText(c, delta)
%The header text read_stan_csv builds (read_stan_csv.m:16-35): comment
%lines plus the four lines after the column-name row, each with '\n'.
[comments, post] = localHeaderLines(c, delta);
text = sprintf('%s\n', comments{:}, post{:});
end

function localHeadersFromFiles(fit, files)
%Set sim.user_data from the files themselves, with MatlabStan's own reader,
%exactly as StanFit.process_exit_success does (StanFit.m:229-230, 265).
m = fit.Store;
ud = cell(1, numel(files));
for k = 1:numel(files)
    if isfile(files{k})
        ud{k} = mstan.read_stan_csv(files{k}, false);
    end
end
m.user_data = ud;
end

function text = localCsvBody(nrows, c, seed)
%The head of a CmdStan chain CSV for chain C (echo comments, column names,
%adaptation comments) followed by NROWS draw rows.
if nargin < 3
    seed = '12345';
end
[comments, post] = localHeaderLines(c, '0.95', seed);
lines = [comments, ...
    {'lp__,accept_stat__,stepsize__,treedepth__,n_leapfrog__,divergent__,energy__,theta'}, ...
    post];
for k = 1:nrows
    lines{end+1} = sprintf('%.6g,0.%06d,0.514,2,3,0,%.6g,0.%04d', ...
        -7 - k / 1000, mod(k * 7919, 1000000), 8 + k / 1000, mod(k, 10000)); %#ok<AGROW>
end
text = [strjoin(lines, newline) newline];
end

function text = localTimingBlock(w, s, t, eol)
%CmdStan 2.38.0's timing block, built the way the source builds it:
%stan/src/stan/services/util/mcmc_writer.hpp:198-216 (write_timing) writes an
%empty comment, then title + warmup, then blanks(numel(title)) + sampling,
%then blanks + total, then an empty comment, with title ' Elapsed Time: '.
%The sample writer's comment prefix is '# ' (src/cmdstan/command.hpp:231-232)
%and an empty comment is the prefix alone (stream_writer.hpp operator()()).
%Compare src/test/interface/example_output/bernoulli_chain_1.csv.
title = ' Elapsed Time: ';
pad = blanks(numel(title));
text = ['# ' eol ...
    '# ' title w ' seconds (Warm-up)' eol ...
    '# ' pad s ' seconds (Sampling)' eol ...
    '# ' pad t ' seconds (Total)' eol ...
    '# ' eol];
end

function file = localWrite(folder, name, text)
file = fullfile(folder, name);
fid = fopen(file, 'w');
assert(fid > 0, 'could not create %s', file);
fwrite(fid, text, 'char');
fclose(fid);
end
