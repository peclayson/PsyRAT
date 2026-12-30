classdef TestGammaSsrhoKernels < PsyRATTestBase
    % Deterministic tests of the numerical kernels of Gamma design 21:
    % participant-specific generalizability (G) and dependability (D) of the
    % difference between two events, with a participant-specific residual
    % (Gaussian-copula) correlation. No CmdStan.
    %
    % WHAT THE REFERENCE VALUES ARE. Every expected number that matters here
    % was produced outside the toolbox, by the Python programs of the Gamma
    % 21 feasibility study, and is read from tests/fixtures/gamma_ssrho (the
    % README and the generator in that folder say where each value comes
    % from):
    %
    %   * pilot24_replay.mat: the retained marginal draws of a simulated
    %     80-participant, 24-pair data set. The participant correlations,
    %     the per-draw G and D and the participant quantiles are the ones
    %     the study's pilot scripts computed from those same draws with the
    %     pilot's uniform stream. The spread statistic and the values of the
    %     numerical checks are the ones the frozen fitter computed; they do
    %     not depend on the uniforms;
    %   * pilot24_chain1_excerpt.csv: the first two saved draws of one chain
    %     file, byte for byte, with the row hash the reference recorded;
    %   * thinning_reference.csv: the saved iterations NumPy selects;
    %   * fixed_parameter_*.csv: seven fixed-parameter cases with values from
    %     an independent numerical integration (49 comparisons).
    %
    % What is NOT compared here: the frozen fitter draws its uniforms from a
    % NumPy generator. A draw-for-draw comparison with that stream, and the
    % retry grid against the fitter, belong to the recorded replay.
    %
    % So a pass means the toolbox agrees with an independent implementation
    % on the same inputs. It does not mean the method recovers the truth;
    % that rests on the archived simulation study, not on this file.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties (Constant)
        % Agreement required with the reference on identical inputs.
        RhoTol = 1e-9
        CoefTol = 1e-9
    end

    methods (Test)

        %% Fixtures
        function testFixtureFilesMatchTheirRecordedHashes(testCase)
            % The reference values are only as good as their provenance. The
            % generator records the SHA-256 of every file it read and of
            % every file it wrote; a fixture that was edited or regenerated
            % without its provenance record fails here.
            folder = localFixtureDir(testCase);
            prov = readtable(fullfile(folder, 'provenance.csv'), 'TextType', 'string', 'Delimiter', ',');
            fixtures = prov(prov.role == "fixture", :);
            testCase.verifyEqual(sort(fixtures.file)', sort(["pilot24_replay.mat", ...
                "pilot24_chain1_excerpt.csv", "pilot24_diagnostics.mat", ...
                "fixed_parameter_fixtures.csv", "fixed_parameter_reference.csv", ...
                "thinning_reference.csv"]));
            for k = 1:height(fixtures)
                testCase.verifyEqual(string(psyrat_hash_file(fullfile(folder, fixtures.file(k)))), ...
                    fixtures.sha256(k), sprintf('%s does not match provenance.csv.', fixtures.file(k)));
            end
            sources = prov(prov.role == "source", :);
            testCase.verifyEqual(height(sources), 14);
            testCase.verifyTrue(all(~cellfun(@isempty, regexp(cellstr(prov.sha256), '^[0-9a-f]{64}$', 'once'))));
            % The chain hashes stored inside the fixture are the recorded ones.
            fx = localFixture(testCase);
            for c = 1:4
                row = sources.file == sprintf("pilot/24/chain%d.csv", c);
                testCase.verifyEqual(string(fx.source.chain_sha256{c}), sources.sha256(row));
            end
        end

        %% Frozen constants
        function testPolicyPinsTheFrozenConstants(testCase)
            % The policy function is the single home of the frozen numbers.
            % These literals are copied from the frozen specification, so an
            % edit to the policy fails here until the specification changes.
            P = psyrat_gamma_ssrho_policy();
            testCase.verifyEqual(P.freeze_sha256, ...
                '9d24d9eb591e6f38d576ebfdfe78a4fea0f5b75854205e26c8c51ce61b281440');
            testCase.verifyEqual(P.cutoffs_sha256, ...
                '3f4bd090457744f079408c519b77b4ae64e3abe67a92709a89cf7878ecfb6cc0');
            testCase.verifyEqual(P.cutoff.pairs, [24 40]);
            testCase.verifyEqual(P.cutoff.value, [0.1276721312339279 0.10443991622969952]);
            % The calibration fits ran on CmdStan 2.36.0 (FREEZE.md). A
            % rerun of all 998 calibration fits under CmdStan 2.38.0
            % reproduced them draw for draw, so a decision is made for draws
            % from either build and from no other.
            testCase.verifyEqual(P.cutoff.cmdstan_version, '2.36.0');
            testCase.verifyEqual(P.cutoff.reproduced_cmdstan_versions, {'2.38.0'});
            testCase.verifyEqual(P.cutoff.reproduced_fits, 998);
            testCase.verifyEqual(P.cutoff.reproduced_fits, numel(P.cutoff.pairs) * P.cutoff.planned);
            testCase.verifyEqual([P.sampler.init_radius, P.sampler.sig_figs, P.sampler.adapt_delta, ...
                P.sampler.max_depth, P.sampler.retry_adapt_delta, P.sampler.retry_iter_factor], ...
                [0.1 15 0.90 10 0.95 2]);
            testCase.verifyEqual([P.diag.rhat_retry, P.diag.ess_retry, P.diag.ebfmi_min, ...
                P.diag.rhat_flag, P.diag.ess_flag], [1.05 100 0.30 1.01 400]);
            testCase.verifyEqual([P.cond.thin, P.cond.retry_thin], [32 64]);
            testCase.verifyEqual(P.cond.grid, [720 96 60]);
            testCase.verifyEqual(P.cond.ref_grid, [1440 192 120]);
            testCase.verifyEqual(P.cond.retry_grid, [1440 192 120]);
            testCase.verifyEqual(P.cond.retry_ref_grid, [1800 240 150]);
            testCase.verifyEqual([P.cond.h_max, P.cond.loc_max, P.cond.sd_max, P.cond.clip], ...
                [3.6 1.8 1.8 1e-12]);
            testCase.verifyEqual([P.cond.refinement_max, P.cond.half_diff_max, P.cond.edge_mass_max], ...
                [0.005 0.01 1e-3]);
            testCase.verifyEqual(P.score.orders, [16 24]);
            testCase.verifyEqual(P.score.retry_orders, [34 46]);
            testCase.verifyEqual(P.score.tol, 2e-5);
            testCase.verifyEqual(P.score.quantiles, [0.025 0.5 0.975]);
            testCase.verifyEqual([P.evaluated.nsub, P.evaluated.chains, P.evaluated.warmup, ...
                P.evaluated.saved, P.evaluated.score_pairs], [80 4 750 500 24]);
            testCase.verifyEqual(P.evaluated.pairs, [24 40]);
            % The normalization limit of one draw's population cells
            % (pilot_stage2.py) lives in the policy like every other limit.
            testCase.verifyEqual(P.cond.cell_sum_tol, 1e-10);
            % What the evidence was produced with, for the disclosure lines:
            % the CmdStan build, and the generator's median participant
            % correlation and between-participant spreads (FREEZE.md and
            % the evaluation report).
            testCase.verifyEqual(P.evidence, struct('cmdstan_version', '2.36.0', 'median_rho', 0.40, ...
                'spread', [0 0.30]));
        end

        %% Hashing and the uniform stream
        function testSha256KnownAnswers(testCase)
            % Published test vectors of SHA-256.
            testCase.verifyEqual(psyrat_gamma_ssrho_sha256('abc'), ...
                'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
            testCase.verifyEqual(psyrat_gamma_ssrho_sha256(uint8([])), ...
                'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855');
            [hex, digest] = psyrat_gamma_ssrho_sha256(uint8('abc'));
            testCase.verifyEqual(numel(digest), 32);
            testCase.verifyEqual(lower(reshape(dec2hex(digest, 2)', 1, [])), hex);
            % Bytes above 127, which a signed byte cannot hold as they are.
            % Expected values from Python's hashlib.
            testCase.verifyEqual(psyrat_gamma_ssrho_sha256(uint8(0:255)), ...
                '40aff2e9d2d8922e47afd4648e6967497158785fbd1da870e7110266bf944880');
            testCase.verifyEqual(psyrat_gamma_ssrho_sha256(uint8([200 255 128 0 127])), ...
                'c503c54af332a5e52ba8378b35ea4dfdf1222f07265c49844b3554224b82b1f2');
        end

        function testUniformsMatchAnIndependentConstruction(testCase)
            % Expected values computed with Python's hashlib from the key
            % text: first six digest bytes, big-endian, (bits + 0.5) / 2^48.
            u = psyrat_gamma_ssrho_uniform('g21-pilot-01', 24, 1, 1, [0 1]);
            testCase.verifyEqual(u, [0.34506601881513355 0.913399712107049], 'AbsTol', 0);
            testCase.verifyEqual(psyrat_gamma_ssrho_uniform('g21-pilot-01', 40, 4, 500, 80), ...
                0.8486063372696879, 'AbsTol', 0);
            testCase.verifyEqual(psyrat_gamma_ssrho_uniform('psyrat-gamma21/12345', 24, 2, 17, 3), ...
                0.2745530983470008, 'AbsTol', 0);
            % Strictly inside (0, 1), and a function of the key only.
            v = psyrat_gamma_ssrho_uniform('k', 24, 3, 250, 0:200);
            testCase.verifyTrue(all(v > 0 & v < 1));
            testCase.verifyEqual(psyrat_gamma_ssrho_uniform('k', 24, 3, 250, 0:200), v);
            testCase.verifyNotEqual(psyrat_gamma_ssrho_uniform('k', 24, 3, 251, 0), v(1));
        end

        %% Thinning
        function testThinningSelectsTheReferenceIterations(testCase)
            % The reference implementation recorded which saved iterations
            % it retained (paired.csv). The rule must select the same ones.
            fx = localFixture(testCase);
            sel = psyrat_gamma_ssrho_thin(500, 32);
            for c = 1:4
                testCase.verifyEqual(sel(:), fx.keys.draw(fx.keys.chain == c));
            end
            testCase.verifyEqual(sel([1 end]), [1 500]);
            % The frozen fitter selects numpy.linspace(1, saved, count,
            % dtype=int). The four cases the method reaches, as NumPy
            % returned them.
            % The value column holds whole numbers, a version and a digest,
            % so it is read as text and converted where it is a number.
            file = fullfile(localFixtureDir(testCase), 'thinning_reference.csv');
            opts = detectImportOptions(file, 'Delimiter', ',', 'TextType', 'string');
            opts = setvartype(opts, {'kind', 'value'}, 'string');
            T = readtable(file, opts);
            cases = T(T.kind == "case", :);
            testCase.verifyEqual(height(cases), 2 * (32 + 64));
            for pair = [500 1000 500 1000; 32 32 64 64]
                rows = cases(cases.saved == pair(1) & cases.count == pair(2), :);
                testCase.verifyEqual(rows.position', 1:pair(2));
                testCase.verifyEqual(psyrat_gamma_ssrho_thin(pair(1), pair(2)), ...
                    str2double(rows.value)', sprintf('%d saved, %d kept', pair(1), pair(2)));
            end
            % Every chain length from 64 to 2,000 at both counts: the
            % SHA-256 of the selections, written one case per line, equals
            % the one computed from NumPy's selections.
            sweep = T(T.kind == "sweep", :);
            listing = cell(1, 2 * (sweep.count - sweep.saved + 1));
            k = 0;
            for saved = sweep.saved:sweep.count
                for count = [32 64]
                    k = k + 1;
                    kept = psyrat_gamma_ssrho_thin(saved, count);
                    listing{k} = sprintf('%d,%d:%s\n', saved, count, strjoin(compose('%d', kept), ','));
                end
            end
            testCase.verifyEqual(k, sweep.position);
            testCase.verifyEqual(string(psyrat_gamma_ssrho_sha256([listing{:}])), sweep.value);
            % First and last are always kept, and positions strictly increase.
            for saved = [64 65 100 1000 1999]
                for count = [32 64]
                    s = psyrat_gamma_ssrho_thin(saved, count);
                    testCase.verifyEqual(numel(s), count);
                    testCase.verifyEqual(s([1 end]), [1 saved]);
                    testCase.verifyTrue(all(diff(s) >= 1));
                end
            end
        end

        function testThinningRefusesTooFewSavedIterations(testCase)
            testCase.verifyError(@() psyrat_gamma_ssrho_thin(31, 32), 'psyrat_gamma_ssrho:thinInput');
            testCase.verifyError(@() psyrat_gamma_ssrho_thin(500, 1), 'psyrat_gamma_ssrho:thinInput');
            testCase.verifyError(@() psyrat_gamma_ssrho_thin(500.5, 32), 'psyrat_gamma_ssrho:thinInput');
        end

        %% Reading chain files
        function testRowReaderReproducesTheReferenceIdentity(testCase)
            % A byte-exact excerpt of a real chain file: its header, its
            % first two saved draws and its footer.
            fx = localFixture(testCase);
            R = psyrat_gamma_ssrho_csvrows(fullfile(localFixtureDir(testCase), 'pilot24_chain1_excerpt.csv'));
            testCase.verifyEqual(R.nrows, 2);
            testCase.verifyTrue(R.complete);
            testCase.verifyEqual(numel(R.names), 799);
            testCase.verifyEqual(size(R.draws), [2 799]);
            % The row hash equals the one the reference implementation
            % computed from the same bytes (chain 1, saved iteration 1).
            first = find(fx.keys.chain == 1 & fx.keys.draw == 1);
            testCase.verifyEqual(R.linehash{1}, fx.linehash{first});
            testCase.verifyNotEqual(R.linehash{2}, R.linehash{1});
            % The values are the ones stored for that retained draw.
            [found, col] = ismember(fx.names, R.names);
            testCase.verifyTrue(all(found));
            testCase.verifyEqual(R.draws(1, col), fx.rows(first, :), 'AbsTol', 0);
            % Sampler settings recorded in the file header.
            testCase.verifyEqual(R.meta.seed, '2101324');
            testCase.verifyEqual(R.meta.num_samples, '500');
            testCase.verifyEqual(R.meta.num_warmup, '750');
            testCase.verifyEqual(R.meta.delta, '0.9');
            testCase.verifyEqual(R.meta.max_depth, '10');
            testCase.verifyEqual(R.meta.init, '0.1');
            testCase.verifyEqual(R.meta.sig_figs, '15');
            testCase.verifyEqual(R.meta.save_warmup, 'false');
            testCase.verifyEqual([R.meta.stan_version_major '.' R.meta.stan_version_minor '.' ...
                R.meta.stan_version_patch], '2.36.0');
            testCase.verifyEqual(R.sha256, psyrat_hash_file(R.file));
        end

        function testRowReaderHandlesWarmupFooterAndDamage(testCase)
            folder = tempname; mkdir(folder);
            testCase.addTeardown(@() rmdir(folder, 's'));
            head = sprintf('# seed = 7\n#     save_warmup = %s\nlp__,a,b\n', 'false');
            foot = sprintf('# \n#  Elapsed Time: 1 seconds (Warm-up)\n#                2 seconds (Sampling)\n#                3 seconds (Total)\n# \n');
            body = sprintf('-1.5,0.25,3\n\n# Adaptation terminated\n-2.5,0.5,4\n');

            % Complete file: two draws, blank line and comments skipped.
            f = localWrite(folder, 'ok.csv', [head body foot]);
            R = psyrat_gamma_ssrho_csvrows(f);
            testCase.verifyEqual(R.draws, [-1.5 0.25 3; -2.5 0.5 4]);
            testCase.verifyTrue(R.complete);
            testCase.verifyEqual(R.names, {'lp__', 'a', 'b'});
            testCase.verifyEqual(R.linehash{2}, psyrat_gamma_ssrho_sha256(sprintf('-2.5,0.5,4\n')));

            % No footer: the rows are returned, but the file is not complete.
            R = psyrat_gamma_ssrho_csvrows(localWrite(folder, 'cut.csv', [head body]));
            testCase.verifyFalse(R.complete);
            testCase.verifyEqual(R.nrows, 2);

            % Saved warmup: only rows after the adaptation notice count.
            warm = strrep(head, 'false', 'true');
            R = psyrat_gamma_ssrho_csvrows(localWrite(folder, 'warm.csv', [warm body foot]));
            testCase.verifyEqual(R.draws, [-2.5 0.5 4]);

            % A row with a missing value, a row after the footer, a file
            % without a header, and a missing file are errors.
            bad = localWrite(folder, 'short.csv', [head sprintf('-1.5,0.25\n') foot]);
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(bad), 'psyrat_gamma_ssrho:csvRow');
            late = localWrite(folder, 'late.csv', [head body foot sprintf('-3.5,0.75,5\n')]);
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(late), 'psyrat_gamma_ssrho:csvRow');
            none = localWrite(folder, 'none.csv', sprintf('# seed = 7\n'));
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(none), 'psyrat_gamma_ssrho:csvHeader');
            dup = localWrite(folder, 'dup.csv', sprintf('lp__,a,a\n1,2,3\n'));
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(dup), 'psyrat_gamma_ssrho:csvHeader');
            % Adjacent commas in the header are an empty column name, not a
            % column that silently disappears.
            gap = localWrite(folder, 'gap.csv', sprintf('lp__,,a\n1,2,3\n'));
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(gap), 'psyrat_gamma_ssrho:csvHeader');
            % A field that is not a number, text after the last value, an
            % empty field and one value too many are malformed draws.
            for damaged = {'-1.5,x,3', '-1.5,0.25,3junk', '-1.5,,3', '-1.5,0.25,3,4', '-1.5,0.25,3,'}
                f = localWrite(folder, 'row.csv', [head sprintf('%s\n', damaged{1}) foot]);
                testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(f), 'psyrat_gamma_ssrho:csvRow', damaged{1});
            end
            % Values CmdStan can write are still read: exponents, signs,
            % a carriage return before the line feed.
            f = localWrite(folder, 'forms.csv', [head sprintf('-1.5e+00,2.5E-1,+3\r\n') foot]);
            R = psyrat_gamma_ssrho_csvrows(f);
            testCase.verifyEqual(R.draws, [-1.5 0.25 3]);
            testCase.verifyError(@() psyrat_gamma_ssrho_csvrows(fullfile(folder, 'absent.csv')), ...
                'psyrat_gamma_ssrho:csvOpen');
        end

        %% Parameters of the retained draws
        function testParamsBuildsParticipantQuantities(testCase)
            fx = localFixture(testCase);
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows(1:3, :), fx.data);
            testCase.verifySize(par.r_id, [3 80 4]);
            testCase.verifySize(par.r_trl, [3 24 2]);
            % Recompute one participant of one draw from the named columns.
            d = 2; p = 37;
            val = @(name) fx.rows(d, strcmp(fx.names, name));
            z = unique(fx.data.Xdim_vec(fx.data.ID == p));
            testCase.verifyEqual(numel(z), 1);
            testCase.verifyEqual(par.z(p), z);
            for e = 1:2
                alpha = fx.data.mu_offset(e) + val(sprintf('b.%d', e)) + z * val(sprintf('b_dim%d.1', e));
                testCase.verifyEqual(par.alpha(d, p, e), alpha, 'AbsTol', 1e-14);
                testCase.verifyEqual(par.own(d, p, e), alpha + val(sprintf('r_id.%d.%d', p, e)), 'AbsTol', 1e-14);
                logsd = fx.data.log_sigma_offset(e) + val(sprintf('b_sigma.%d', e)) + ...
                    z * val(sprintf('b_sigma_dim%d.1', e)) + val(sprintf('r_id.%d.%d', p, e + 2));
                testCase.verifyEqual(par.sd(d, p, e), exp(logsd), 'RelTol', 1e-14);
            end
        end

        function testParamsRefusesWrongInputs(testCase)
            fx = localFixture(testCase);
            % A column the method needs is missing.
            keep = ~strcmp(fx.names, 'cor_i');
            testCase.verifyError(@() psyrat_gamma_ssrho_params(fx.names(keep), fx.rows(1, keep), fx.data), ...
                'psyrat_gamma_ssrho:paramsColumn');
            % The moderator varies within a participant.
            data = fx.data;
            k = find(data.ID == 5, 1);
            data.Xdim_vec(k) = data.Xdim_vec(k) + 1;
            testCase.verifyError(@() psyrat_gamma_ssrho_params(fx.names, fx.rows(1, :), data), ...
                'psyrat_gamma_ssrho:paramsModerator');
            % Names and values do not line up.
            testCase.verifyError(@() psyrat_gamma_ssrho_params(fx.names(1:end - 1), fx.rows(1, :), fx.data), ...
                'psyrat_gamma_ssrho:paramsInput');
        end

        %% Stage 2: participant correlations
        function testStage2ReproducesTheReferenceDrawForDraw(testCase)
            % All 128 retained draws by 80 participants, with the uniforms
            % of the reference run. The spread statistic is the value the
            % frozen implementation reported for these chains.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows, fx.data);
            S = psyrat_gamma_ssrho_stage2(par, fx.keys, fx.data, localUniforms(fx), P.cond, false);
            testCase.verifyTrue(S.passed, S.error);
            testCase.verifyEmpty(S.error);
            testCase.verifyEqual(S.retained, 128);
            testCase.verifyEqual(S.clipped, 0);
            testCase.verifyEqual(nnz(abs(S.rho - fx.ref.rho) > testCase.RhoTol), 0);
            testCase.verifyEqual(S.hyper, fx.ref.hyper, 'AbsTol', 1e-12);
            testCase.verifyEqual(S.statistic, fx.ref.statistic, 'AbsTol', 1e-12);
            testCase.verifyEqual(fx.ref.statistic, 0.218643487353012);
            testCase.verifyEqual(sum(S.mass, 2), ones(128, 1), 'AbsTol', 1e-10);
            testCase.verifyEqual(S.grid, [720 96 60]);
            testCase.verifyLessThan(S.refinement, P.cond.refinement_max);
            testCase.verifyLessThan(S.half_difference, P.cond.half_diff_max);
            % The numerical checks of the frozen fitter on the same chains.
            % They do not depend on the uniforms, so they must be reproduced
            % although the fitter drew different uniforms.
            testCase.verifyEqual(S.retained, fx.ref.frozen.retained);
            testCase.verifyEqual(S.clipped, fx.ref.frozen.clipped);
            testCase.verifyEqual(S.refinement, fx.ref.frozen.refinement, 'AbsTol', 1e-12);
            testCase.verifyEqual(S.half_difference, fx.ref.frozen.half_difference, 'AbsTol', 1e-12);
            testCase.verifyEqual(S.hyper_edge, fx.ref.frozen.hyper_edge, 'RelTol', 1e-6);
            testCase.verifyEqual(S.passed, fx.ref.frozen.passed);
            testCase.verifyEqual(fx.ref.frozen.refinement, 0.0004575071599642877);
            testCase.verifyEqual(fx.ref.frozen.half_difference, 0.004729782705039737);
        end

        function testStage2DependsOnDrawIdentityNotPosition(testCase)
            % Each retained draw gets its own uniforms from its chain and
            % saved iteration, so reordering the draws reorders the rows of
            % the result and changes nothing else. The statistic and the
            % odd/even check are computed in chain order and then sampling
            % order, whatever order the rows arrive in, so they are the same
            % numbers bit for bit.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            pick = [1:8, 33:40];                 % chain 1 and chain 2, 8 draws each
            order = pick(randperm(RandStream('mt19937ar', 'Seed', 2101), numel(pick)));
            testCase.assertNotEqual(order, pick);
            Sa = localStage2(fx, pick, P.cond);
            Sb = localStage2(fx, order, P.cond);
            [~, back] = ismember(pick, order);
            testCase.verifyEqual(Sb.rho(back, :), Sa.rho, 'AbsTol', 0);
            testCase.verifyEqual(Sb.hyper(back, :), Sa.hyper, 'AbsTol', 0);
            testCase.verifyEqual(Sb.mass(back, :), Sa.mass, 'AbsTol', 0);
            testCase.verifyEqual(Sb.statistic, Sa.statistic, 'AbsTol', 0);
            testCase.verifyEqual(Sb.half_difference, Sa.half_difference, 'AbsTol', 0);
            testCase.verifyEqual(Sb.refinement, Sa.refinement, 'AbsTol', 0);
            testCase.verifyEqual(Sb.passed, Sa.passed);
            % The odd/even split is over positions in chain and sampling
            % order: swapping two neighboring rows of the input must not
            % change it, although it changes which rows sit at odd places.
            swapped = pick; swapped([1 2]) = pick([2 1]);
            Sw = localStage2(fx, swapped, P.cond);
            testCase.verifyEqual(Sw.half_difference, Sa.half_difference, 'AbsTol', 0);
            % A subset reproduces the reference rows for the draws it holds.
            testCase.verifyEqual(nnz(abs(Sa.rho - fx.ref.rho(pick, :)) > testCase.RhoTol), 0);
            % The statistic does not depend on the uniforms at all.
            other = @(c, j) psyrat_gamma_ssrho_uniform('another-stream', 24, c, j, 0:80);
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows(pick, :), fx.data);
            keys = struct('chain', fx.keys.chain(pick), 'draw', fx.keys.draw(pick));
            Sc = psyrat_gamma_ssrho_stage2(par, keys, fx.data, other, P.cond, false);
            testCase.verifyEqual(Sc.statistic, Sa.statistic, 'AbsTol', 0);
            testCase.verifyGreaterThan(max(abs(Sc.rho(:) - Sa.rho(:))), 1e-3);
        end

        function testStage2RetryUsesTheFinerGrid(testCase)
            % The retry doubles the grid. On the same draws the correlations
            % move by far less than the grid step and the statistic by less
            % than the refinement limit.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            pick = [1 2 33 34];
            Sa = localStage2(fx, pick, P.cond);
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows(pick, :), fx.data);
            keys = struct('chain', fx.keys.chain(pick), 'draw', fx.keys.draw(pick));
            Sr = psyrat_gamma_ssrho_stage2(par, keys, fx.data, localUniforms(fx), P.cond, true);
            testCase.verifyEqual(Sr.grid, [1440 192 120]);
            testCase.verifyEqual(Sr.ref_grid, [1800 240 150]);
            testCase.verifySize(Sr.mass, [4 120]);
            testCase.verifyLessThan(abs(Sr.statistic - Sa.statistic), P.cond.refinement_max);
            testCase.verifyLessThan(Sr.refinement, P.cond.refinement_max);
        end

        function testStage2ReportsANumericalFailureWithoutThrowing(testCase)
            % A score that cannot be transformed makes the stage fail
            % closed: no statistic, a reason, and no error, because the
            % caller decides whether the single retry is still available.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            data = fx.data;
            data.meas1(10) = NaN;
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows(1:2, :), data);
            keys = struct('chain', fx.keys.chain(1:2), 'draw', fx.keys.draw(1:2));
            S = psyrat_gamma_ssrho_stage2(par, keys, data, localUniforms(fx), P.cond, false);
            testCase.verifyFalse(S.passed);
            testCase.verifyTrue(isnan(S.statistic));
            testCase.verifyNotEmpty(S.error);
            % A wrong uniform source is a programming error and must surface.
            bad = @(c, j) [0.5, 1.5 * ones(1, 80)];
            testCase.verifyError(@() psyrat_gamma_ssrho_stage2(par, keys, fx.data, bad, P.cond, false), ...
                'psyrat_gamma_ssrho:stage2Uniforms');
            short = @(c, j) 0.5 * ones(1, 80);
            testCase.verifyError(@() psyrat_gamma_ssrho_stage2(par, keys, fx.data, short, P.cond, false), ...
                'psyrat_gamma_ssrho:stage2Uniforms');
        end

        function testStage2RefusesKeysThatBreakItsContract(testCase)
            % The grid refinement check is made on the first saved draw of
            % each chain. If that draw is not among the retained ones the
            % check would not run, the recorded refinement would stay at
            % zero, and the stage would look as if it had passed. The keys
            % are therefore checked before anything is computed.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            run = @(rows, keys) psyrat_gamma_ssrho_stage2( ...
                psyrat_gamma_ssrho_params(fx.names, fx.rows(rows, :), fx.data), keys, fx.data, ...
                localUniforms(fx), P.cond, false);
            keysOf = @(rows) struct('chain', fx.keys.chain(rows), 'draw', fx.keys.draw(rows));
            % Chain 1 without its first saved draw.
            testCase.assertEqual(fx.keys.draw([2 3])' > 1, [true true]);
            testCase.verifyError(@() run([2 3], keysOf([2 3])), 'psyrat_gamma_ssrho:stage2Keys');
            % Chain 2 present without its first saved draw, chain 1 complete.
            testCase.verifyError(@() run([1 2 34], keysOf([1 2 34])), 'psyrat_gamma_ssrho:stage2Keys');
            % The same draw named twice.
            testCase.verifyError(@() run([1 2 2], keysOf([1 2 2])), 'psyrat_gamma_ssrho:stage2Keys');
            % Keys that do not match the rows of the parameters.
            testCase.verifyError(@() run([1 2], keysOf([1 2 3])), 'psyrat_gamma_ssrho:stage2Keys');
            % A saved iteration that is not a positive whole number.
            bad = keysOf([1 2]); bad.draw(2) = 16.5;
            testCase.verifyError(@() run([1 2], bad), 'psyrat_gamma_ssrho:stage2Keys');
            bad = keysOf([1 2]); bad.chain(2) = 0;
            testCase.verifyError(@() run([1 2], bad), 'psyrat_gamma_ssrho:stage2Keys');
        end

        function testStage2ChecksFailWhenALimitIsNotMet(testCase)
            % The three numerical checks gate the result. Tightening a limit
            % below the value the run attains must turn passed off and name
            % the check; the estimates themselves are unchanged.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            pick = [1:4, 33:36];
            % The limits are loosened first so that the starting point is a
            % pass whatever this small subset attains, and each limit is
            % then set just below and exactly at the attained value: the
            % comparison is strict, so a value equal to its limit fails.
            Sa = localStage2(fx, pick, P.cond);
            loose = P.cond;
            loose.refinement_max = 2 * Sa.refinement;
            loose.half_diff_max = 2 * Sa.half_difference;
            loose.edge_mass_max = max(2 * max(Sa.hyper_edge, Sa.person_edge), realmin);
            S0 = localStage2(fx, pick, loose);
            testCase.assertTrue(S0.passed, S0.error);
            testCase.assertGreaterThan(Sa.refinement, 0);
            testCase.assertGreaterThan(Sa.half_difference, 0);
            for limit = {'refinement_max', 'half_diff_max'}
                attained = Sa.(strrep(strrep(limit{1}, '_max', ''), 'half_diff', 'half_difference'));
                for value = [attained / 2, attained]
                    cond = loose;
                    cond.(limit{1}) = value;
                    Sb = localStage2(fx, pick, cond);
                    testCase.verifyFalse(Sb.passed, sprintf('%s = %.17g', limit{1}, value));
                    testCase.verifyNotEmpty(Sb.error);
                    testCase.verifyEqual(Sb.rho, Sa.rho, 'AbsTol', 0);
                    testCase.verifyEqual(Sb.statistic, Sa.statistic, 'AbsTol', 0);
                end
            end
            % The reason names the three checks with their values.
            cond = loose; cond.half_diff_max = Sa.half_difference / 2;
            Sc = localStage2(fx, pick, cond);
            testCase.verifySubstring(Sc.error, 'refinement');
            testCase.verifySubstring(Sc.error, 'odd/even difference');
            testCase.verifySubstring(Sc.error, 'boundary mass');
            % Boundary mass: a limit at the attained value fails as well.
            edge = max(Sa.hyper_edge, Sa.person_edge);
            testCase.assertGreaterThan(edge, 0);
            cond = loose; cond.edge_mass_max = edge;
            Sd = localStage2(fx, pick, cond);
            testCase.verifyFalse(Sd.passed);
        end

        %% Stage 3 and the scorer
        function testStage3AndScoreReproduceTheReference(testCase)
            % Per-draw G and D for a 24-pair score, and the participant
            % medians and 2.5th and 97.5th percentiles, from the reference
            % correlations of the same retained draws.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows, fx.data);
            C = psyrat_gamma_ssrho_stage3(par, fx.ref.rho, P.score.orders);
            sc = psyrat_gamma_ssrho_score(C, fx.ref.score_pairs, P.score, true);
            testCase.verifyEqual(sc.first_bad, 0);
            testCase.verifyEqual(sc.final_bad, 0);
            testCase.verifyFalse(sc.retried);
            testCase.verifyFalse(any(sc.need(:)));
            testCase.verifyEqual(nnz(abs(sc.coef(:, :, 1) - fx.ref.G) > testCase.CoefTol), 0);
            testCase.verifyEqual(nnz(abs(sc.coef(:, :, 2) - fx.ref.D) > testCase.CoefTol), 0);
            testCase.verifySize(sc.q, [3 80 2]);
            testCase.verifyEqual(nnz(abs(sc.q - fx.ref.q) > testCase.CoefTol), 0);
            % D counts the trial main effect as error, so it cannot exceed G.
            testCase.verifyTrue(all(sc.coef(:, :, 2) <= sc.coef(:, :, 1), 'all'));
        end

        function testFixedParameterCasesAgainstIndependentIntegration(testCase)
            % Seven cases by seven quantities (49 comparisons). Tolerances
            % are the ones the reference table carries: 2e-6 for G and D and
            % 2e-4 for the components.
            P = psyrat_gamma_ssrho_policy();
            folder = localFixtureDir(testCase);
            f = readtable(fullfile(folder, 'fixed_parameter_fixtures.csv'), 'TextType', 'string');
            ref = readtable(fullfile(folder, 'fixed_parameter_reference.csv'), 'TextType', 'string');
            testCase.assertEqual(height(f), 7);
            testCase.assertEqual(height(ref), 49);
            metrics = {'cov', 'atMean', 'P', 'T', 'R', 'G', 'D'};
            value = zeros(height(f), numel(metrics));
            for j = 1:height(f)
                value(j, :) = localFixedCase(f(j, :), P);
            end
            npass = 0;
            for k = 1:height(ref)
                j = find(f.name == ref.fixture(k));
                m = find(strcmp(metrics, ref.metric(k)));
                testCase.assertNumElements(j, 1);
                testCase.assertNumElements(m, 1);
                isCoef = any(strcmp(ref.metric(k), {'G', 'D'}));
                testCase.verifyEqual(ref.tolerance(k), 2e-4 - isCoef * (2e-4 - 2e-6), 'AbsTol', 1e-18);
                ok = abs(value(j, m) - ref.reference(k)) <= ref.tolerance(k);
                testCase.verifyTrue(ok, sprintf('%s %s: toolbox %.12g, reference %.12g', ...
                    ref.fixture(k), ref.metric(k), value(j, m), ref.reference(k)));
                npass = npass + ok;
            end
            testCase.verifyEqual(npass, 49);

            % Properties of the estimand that the cases were built to show.
            val = @(name, key) value(f.name == name, strcmp(metrics, key));
            % The covariance is averaged over trial effects. It is not the
            % covariance at the participant's expected means...
            testCase.verifyGreaterThan(abs(val("positive", 'cov') - val("positive", 'atMean')), 1e-3);
            % ...except when there is no trial variance, where the two agree
            % and G equals D.
            testCase.verifyLessThan(abs(val("no_trial", 'cov') - val("no_trial", 'atMean')), 2e-4);
            testCase.verifyEqual(val("no_trial", 'G'), val("no_trial", 'D'), 'AbsTol', 1e-12);
            % The covariance takes the sign of the correlation.
            testCase.verifyLessThan(val("negative", 'cov'), 0);
            testCase.verifyEqual(val("independent", 'cov'), 0);
            testCase.verifyGreaterThan(val("positive", 'cov'), 0);
            % More pairs give a more reliable score.
            testCase.verifyGreaterThan(val("long_score", 'G'), val("positive", 'G'));
        end

        function testStage3RestrictsTheCovarianceToRequestedCells(testCase)
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            par = psyrat_gamma_ssrho_params(fx.names, fx.rows(1:2, :), fx.data);
            rho = fx.ref.rho(1:2, :);
            full = psyrat_gamma_ssrho_stage3(par, rho, P.score.orders);
            need = false(2, 80);
            need(1, 7) = true; need(2, [3 80]) = true;
            part = psyrat_gamma_ssrho_stage3(par, rho, P.score.orders, need);
            mask = repmat(need, 1, 1, 2);
            testCase.verifyEqual(part.cov(mask), full.cov(mask), 'AbsTol', 1e-13);
            testCase.verifyTrue(all(isnan(part.cov(~mask))));
            % The contrast variances do not depend on the request.
            testCase.verifyEqual(part.signal, full.signal);
            testCase.verifyEqual(part.sumvar, full.sumvar);
        end

        function testScoreQuantilesFollowTheReferenceRule(testCase)
            % Linear interpolation between order statistics at position
            % (n - 1) * p. For 1..4: 1.075, 2.5 and 3.925 on the G scale.
            x = [0.1; 0.2; 0.3; 0.4];
            comp = localComp(x, x, 1);
            P = psyrat_gamma_ssrho_policy();
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, false);
            testCase.verifyEqual(sc.coef(:, 1, 1), x, 'AbsTol', 1e-15);
            testCase.verifyEqual(sc.q(:, 1, 1), [0.1075; 0.25; 0.3925], 'AbsTol', 1e-15);
            % Another interval width.
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, false, 0.5);
            testCase.verifyEqual(sc.quantiles, [0.25 0.5 0.75], 'AbsTol', 1e-15);
            testCase.verifyEqual(sc.q(:, 1, 1), [0.175; 0.25; 0.325], 'AbsTol', 1e-15);
            testCase.verifyError(@() psyrat_gamma_ssrho_score(comp, 1, P.score, false, 1), ...
                'psyrat_gamma_ssrho:scoreCI');
            testCase.verifyError(@() psyrat_gamma_ssrho_score(comp, 0, P.score, false), ...
                'psyrat_gamma_ssrho:scorePairs');
        end

        function testScoreLeavesQuantilesUnresolvedWhenADrawIsUnusable(testCase)
            % 101 distinct draws of a coefficient near 0.5, one of them
            % unusable because the two integration orders disagree. The
            % unusable draw could be anywhere in [0, 1], and moving it from 0
            % to 1 shifts every order statistic in between by one place. With
            % distinct values no quantile survives that: the median and both
            % end points are unresolved (NaN), not guessed.
            P = psyrat_gamma_ssrho_policy();
            g = linspace(0.45, 0.55, 101)';
            coarse = g; coarse(40) = g(40) - 1e-3;      % differs by more than 2e-5
            comp = localComp(coarse, g, 1);
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, false);
            testCase.verifyEqual(sc.first_bad, 2);       % G and D of that draw
            testCase.verifyEqual(sc.final_bad, 2);
            testCase.verifyFalse(sc.valid(40, 1, 1));
            testCase.verifyFalse(any(sc.need(:)));       % no retry available
            testCase.verifyTrue(all(isnan(sc.q(:, 1, 1))));
            testCase.verifyTrue(all(isnan(sc.q(:, 1, 2))));

            % The three quantiles are judged one by one. When the draws
            % around the median are tied, the median does not depend on the
            % unusable draw and is reported, while the end points are not.
            tied = [linspace(0.40, 0.49, 10)'; 0.5 * ones(81, 1); linspace(0.51, 0.60, 10)'];
            coarse = tied; coarse(1) = tied(1) - 1e-3;
            st = psyrat_gamma_ssrho_score(localComp(coarse, tied, 1), 1, P.score, false);
            testCase.verifyEqual(st.q(2, 1, 1), 0.5, 'AbsTol', 1e-15);
            testCase.verifyTrue(isnan(st.q(1, 1, 1)));
            testCase.verifyTrue(isnan(st.q(3, 1, 1)));

            % With the retry available the affected participant is flagged
            % for the higher-order covariance...
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, true);
            need = false(101, 1); need(40) = true;
            testCase.verifyEqual(sc.need, need);
            testCase.verifyTrue(all(isnan(sc.q(:, 1, 1))));
            % ...and once that is supplied and agrees, the draw is usable
            % and every quantile is reported.
            comp.cov_retry = nan(101, 1, 2);
            comp.cov_retry(40, 1, :) = comp.cov(40, 1, 2);
            comp.retry_done = need;
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, true);
            testCase.verifyTrue(sc.retried);
            testCase.verifyEqual(sc.final_bad, 0);
            testCase.verifyFalse(any(sc.need(:)));
            testCase.verifyEqual(sc.coef(:, 1, 1), g, 'AbsTol', 1e-14);
            testCase.verifyTrue(all(isfinite(sc.q(:))));
            % A retry that still disagrees leaves the draw unusable.
            comp.cov_retry(40, 1, 1) = comp.cov(40, 1, 1);
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, true);
            testCase.verifyEqual(sc.final_bad, 2);
            testCase.verifyTrue(isnan(sc.q(1, 1, 1)));
        end

        function testScoreRejectsCoefficientsOutsideTheUnitInterval(testCase)
            % A negative pooled error gives a coefficient above 1, which is
            % unusable even when the two orders agree.
            P = psyrat_gamma_ssrho_policy();
            comp = struct('signal', [1; 1; 1], 'trial', [0; 0; 0], 'interaction', [0; 0; 0], ...
                'sumvar', [1; 1; 1], 'cov', repmat([0.2; 0.9; NaN], 1, 1, 2));
            sc = psyrat_gamma_ssrho_score(comp, 1, P.score, false);
            testCase.verifyEqual(squeeze(sc.valid(:, 1, 1))', [true false false]);
            testCase.verifyEqual(sc.first_bad, 4);
        end

        function testScoreAcceptsOnePairCountPerParticipant(testCase)
            P = psyrat_gamma_ssrho_policy();
            comp = struct('signal', [2 2], 'trial', [1 1], 'interaction', [0 0], ...
                'sumvar', [4 4], 'cov', zeros(1, 2, 2));
            sc = psyrat_gamma_ssrho_score(comp, [10; 40], P.score, false);
            testCase.verifyEqual(sc.coef(1, :, 1), [2 / (2 + 4 / 10), 2 / (2 + 4 / 40)], 'AbsTol', 1e-15);
            testCase.verifyEqual(sc.coef(1, :, 2), [2 / (2 + 5 / 10), 2 / (2 + 5 / 40)], 'AbsTol', 1e-15);
            testCase.verifyError(@() psyrat_gamma_ssrho_score(comp, [10; 20; 30], P.score, false), ...
                'psyrat_gamma_ssrho:scorePairs');
        end

    end
end

%% Helpers

function folder = localFixtureDir(testCase)
folder = fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_ssrho');
end

function fx = localFixture(testCase)
fx = load(fullfile(localFixtureDir(testCase), 'pilot24_replay.mat'));
end

function ufun = localUniforms(fx)
%The uniforms of the reference run: stream prefix and pair count recorded
%with the fixture; index 0 selects the population cell.
ufun = @(c, j) psyrat_gamma_ssrho_uniform(fx.source.uniform_prefix, fx.source.pairs, c, j, 0:80);
end

function S = localStage2(fx, pick, cond)
par = psyrat_gamma_ssrho_params(fx.names, fx.rows(pick, :), fx.data);
keys = struct('chain', fx.keys.chain(pick), 'draw', fx.keys.draw(pick));
S = psyrat_gamma_ssrho_stage2(par, keys, fx.data, localUniforms(fx), cond, false);
end

function f = localWrite(folder, name, text)
f = fullfile(folder, name);
fid = fopen(f, 'w');
fwrite(fid, text, 'char');
fclose(fid);
end

function comp = localComp(coarse, fine, npairs)
%Components that give G = coarse and G = fine at the two orders for one
%participant: signal 1, no interaction, residual variance chosen through
%the covariance. With trial = 0, D equals G.
D = numel(fine);
err = @(g) npairs * (1 ./ g - 1);           % G = 1 / (1 + err / npairs)
sumvar = 4 * ones(D, 1);
comp = struct('signal', ones(D, 1), 'trial', zeros(D, 1), 'interaction', zeros(D, 1), ...
    'sumvar', sumvar, 'cov', cat(3, (sumvar - err(coarse)) / 2, (sumvar - err(fine)) / 2));
end

function row = localFixedCase(p, P)
%One fixed-parameter case: [cov, atMean, P, T, R, G, D]. The case table
%gives the moderator value, the participant's effects on the two log means
%and the two log residual SDs, the two trial SDs, the copula correlation and
%the number of pairs. The population values are fixed across cases.
alpha = log([3, 5]) + p.z * [0.25, -0.12];
par = struct();
par.alpha = reshape(alpha, 1, 1, 2);
par.own = reshape(alpha + [p.personA, p.personB], 1, 1, 2);
par.sd = reshape(exp(log([2.5, 2.1]) + p.z * [-0.20, 0.18] + [p.scaleA, p.scaleB]), 1, 1, 2);
par.sd_id = [0.35, 0.26, 0, 0];
par.sd_trl = [p.trialA, p.trialB];
par.cor_p = 0.45;
par.cor_i = -0.32;
C = psyrat_gamma_ssrho_stage3(par, p.rho, P.score.orders);
sc = psyrat_gamma_ssrho_score(C, p.n, P.score, false);
cov = C.cov(1, 1, 2);
R = C.interaction + C.sumvar - 2 * cov;
%Covariance at the participant's expected means, by the toolbox function
%that the common-correlation design uses. It is the definition this design
%does NOT use; it is here to show the two differ.
own = squeeze(par.own)'; sd = squeeze(par.sd)';
meanScore = exp(own + par.sd_trl.^2 / 2);
nu = 2 * (meanScore ./ sd).^2;
mm = psyrat_gamma_copula_rescov(nu(1), nu(2), p.rho);
row = [cov, mm.value * prod(meanScore), C.signal, C.trial, R, sc.coef(1, 1, 1), sc.coef(1, 1, 2)];
end
