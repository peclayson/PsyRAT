classdef TestGammaDifftrtCellCoordIdentity < PsyRATTestBase
    % The program of the recorded fits of Gamma analyses 15/16 against a dense
    % reference. Needs CmdStan.
    %
    % The program is a fixture (tests/fixtures/gamma_difftrt/cell_program.stan).
    % It samples the collapsed Stan program in other coordinates, and the
    % probability model must be the same. Production now samples that model in the
    % coordinates of psyrat_gamma_trt_cellcoord; tests/fixtures/gamma_trt holds the
    % checks of the program that is fitted now. These tests compile the fixture and
    % compare it with PsyRATGammaDifftrtDensityReference in cell-coordinate mode:
    %   - the log density differs from the dense reference by a constant, on
    %     designs with three and with two occasions, complete and incomplete,
    %     with one and with two moderators, for the plain and the threaded text;
    %   - the reported conditional coefficient moments agree with dense
    %     Gaussian conditioning;
    %   - the regenerated person log residual-SD effects reproduce the sampled
    %     totals, the saved cell and person totals are the ones the reference
    %     rebuilds from the sampled coordinates, and the coefficient outputs
    %     that consumers read are the stated entries of the coefficient matrix;
    %   - data whose interaction indices do not number the observed cells are
    %     rejected;
    %   - with the earlier constants and the earlier occasion-SD core, the
    %     density is the one of the stage-5 prior (the tie to the archived
    %     evidence);
    %   - the regenerated coefficients, person effects and occasion effects
    %     follow their Gaussian conditional distribution given the sampled
    %     state (repeated draws at a fixed state);
    %   - the saved joint log likelihood of the scores (joint_log_lik and
    %     joint_log_lik_event) equals the Gamma log likelihood that the
    %     reference computes from its own predictor, in total and per event,
    %     with no free constant (in every test that uses verifyIdentity);
    %   - the same saved values equal the likelihood term of the model block
    %     itself: CmdStan's log density of the program minus that of the
    %     program without its likelihood statement, and, per event, of the
    %     program restricted to that event's rows minus the same, at the same
    %     draws, for the plain and the threaded text;
    %   - the joint log likelihood block changes no other output: a run of the
    %     program and a run of the same text without the block (the
    %     program of commit de6d7e5), with the same data, seed, initial values
    %     and settings, agree value for value in every column they share,
    %     sampler columns and randomly drawn generated quantities included.
    % What none of this establishes: that chains mix, or how long a fit takes;
    % and that the full grids of the two occasion interactions give the same
    % posterior as the observed levels of the plain program. The reference
    % shares that layout, so the agreement here cannot test it. It rests on the
    % argument that an effect without observations enters no likelihood term,
    % and on fits of both programs to the same data.
    % Whether the checks would notice a wrong program is the subject of
    % TestGammaDifftrtCellCoordControls.

    properties
        cmdstan
        scratch
        recorded   % the program of the recorded fits (text)
        model      % built once per class: the program text does not depend on the data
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
            testCase.recorded = PsyRATGammaDifftrtDensityReference.recordedProgram();
            testCase.model = PsyRATGammaDifftrtDensityReference.compile( ...
                testCase.recorded, testCase.cmdstan, fullfile(testCase.scratch, 'build'));
        end
    end

    methods (Test)
        function testProgramMatchesDenseReference(testCase)
            % Columns: design, moderators, analysis (1 = analysis 15, 2 = analysis 16), seed.
            cases = { ...
                'complete',     1, 1, 20261201; ...
                'one_missing',  1, 1, 20261202; ...
                'holes',        1, 1, 20261203; ...
                'one_missing',  2, 2, 20261204; ...
                'two_complete', 1, 1, 20261205; ...
                'two_missing',  1, 2, 20261206; ...
                'two_missing',  2, 2, 20261207};
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            for k = 1:size(cases, 1)
                tbl = PsyRATGammaDifftrtDensityReference.designTable(cases{k, 1}, cases{k, 2});
                [~, data] = PsyRATGammaDifftrtDensityReference.emit(tbl, cases{k, 3});
                report = PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, data, ...
                    fullfile(testCase.scratch, sprintf('run_%d', k)), prior, cases{k, 4});
                fprintf('Cell-coordinate program, design %s, %d moderator(s), analysis %d: ', cases{k, 1}, cases{k, 2}, 14 + cases{k, 3});
                % verifyIdentity checks the joint log likelihood only when the
                % program saves it; this program must, so that the check
                % cannot be skipped without notice. Availability is read from
                % report.has_joint: a NaN in report.joint means a non-finite
                % saved value, which verifyIdentity fails on.
                testCase.verifyTrue(report.has_joint, 'The program does not save the joint log likelihood of the scores.');
                PsyRATGammaDifftrtCellCoordChecks.verifyIdentity(testCase, report);
                testCase.verifyEqual(data.NOCC, 3 - strncmp(cases{k, 1}, 'two_', 4), 'The design does not have the intended number of occasions.');
            end
        end

        function testThreadedProgramMatchesDenseReference(testCase)
            % The threaded text differs in the likelihood statement only. Built
            % without thread support, reduce_sum runs the same sum serially.
            previous = getenv('PSYRAT_FORCE_AVAILABLE_CORES');
            cleanup = onCleanup(@() setenv('PSYRAT_FORCE_AVAILABLE_CORES', previous)); %#ok<NASGU>
            setenv('PSYRAT_FORCE_AVAILABLE_CORES', '4');
            [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                PsyRATGammaDifftrtDensityReference.designTable('two_missing', 1), 1, {'withinchain', 2});
            code = PsyRATGammaDifftrtDensityReference.recordedProgram(true);
            testCase.assertSubstring(code, 'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);');
            built = PsyRATGammaDifftrtDensityReference.compile(code, testCase.cmdstan, fullfile(testCase.scratch, 'build_threaded'));
            report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                fullfile(testCase.scratch, 'run_threaded'), PsyRATGammaDifftrtDensityReference.cellPrior(), 20261208);
            fprintf('Cell-coordinate program, threaded text, design two_missing: ');
            testCase.verifyTrue(report.has_joint, 'The threaded program does not save the joint log likelihood of the scores.');
            PsyRATGammaDifftrtCellCoordChecks.verifyIdentity(testCase, report);
        end

        function testSavedLikelihoodIsTheLikelihoodTermOfTheModelBlock(testCase)
            % Ties joint_log_lik and joint_log_lik_event to the MODEL BLOCK,
            % not to the reference. The density identity cannot do this: it
            % holds up to a constant, so it is blind to the absolute value of
            % the likelihood term. The comparison with the reference (in
            % verifyIdentity) shows that the saved values are the Gamma
            % likelihood of the reference's predictor; this test shows that
            % they are the term the model block adds to target, so that a
            % convergence or validation statement about joint_log_lik is a
            % statement about the sampled model.
            %
            % How. For each text form the program is compiled together
            % with three programs that differ from it in the likelihood
            % statement only (PsyRATGammaDifftrtCellCoordChecks.likelihoodVariants):
            % without it, and restricted to the rows of event 1 or of event 2.
            % evaluate() samples the program and writes its log
            % density at every draw (log_prob, jacobian=0); the three other
            % programs are evaluated at the same draws with the same command
            % and the same Jacobian setting. Everything except the likelihood
            % cancels in the differences, which must equal the saved values at
            % every draw: the total, and each event, against an independent
            % vectorized selection of that event's rows in the model block.
            % The two event selections must also add up to the total, which
            % checks the test programs themselves.
            %
            % What a failure means: the predictor rebuilt in generated
            % quantities differs from the model block's (a term, a covariance
            % or a scale), the rows are assigned to the wrong event, or the
            % shape and rate differ from the model's likelihood. What a pass
            % does not establish: anything about states the sampler did not
            % visit in these short runs.
            %
            % Columns: threaded text, design, moderators, analysis, seed. Both
            % designs are incomplete (one with three occasions, one with two);
            % each text form is run with one and with two moderators.
            cases = { ...
                false, 'one_missing', 1, 1, 20261214; ...
                false, 'two_missing', 2, 2, 20261215; ...
                true,  'one_missing', 2, 1, 20261216; ...
                true,  'two_missing', 1, 2, 20261217};
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            % The data of the threaded text are emitted with within-chain
            % threading forced on, as in testThreadedProgramMatchesDenseReference;
            % the variable is set only around that emission and restored even on
            % error.
            previous = getenv('PSYRAT_FORCE_AVAILABLE_CORES');
            cleanup = onCleanup(@() setenv('PSYRAT_FORCE_AVAILABLE_CORES', previous)); %#ok<NASGU>
            built = struct('plain', [], 'threaded', []);
            program = struct('plain', testCase.recorded, 'threaded', PsyRATGammaDifftrtDensityReference.recordedProgram(true));
            for k = 1:size(cases, 1)
                form = 'plain'; extra = {};
                if cases{k, 1}
                    form = 'threaded'; extra = {'withinchain', 2};
                    setenv('PSYRAT_FORCE_AVAILABLE_CORES', '4');
                end
                [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                    PsyRATGammaDifftrtDensityReference.designTable(cases{k, 2}, cases{k, 3}), cases{k, 4}, extra);
                setenv('PSYRAT_FORCE_AVAILABLE_CORES', previous);
                if isempty(built.(form))
                    % One build of each text form and of its three variants
                    % serves every design: the text does not depend on the data.
                    if strcmp(form, 'plain')
                        fitted = testCase.model;
                    else
                        testCase.assertSubstring(program.threaded, 'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);');
                        fitted = PsyRATGammaDifftrtDensityReference.compile(program.threaded, testCase.cmdstan, ...
                            fullfile(testCase.scratch, 'build_joint_threaded'));
                    end
                    texts = PsyRATGammaDifftrtCellCoordChecks.likelihoodVariants(testCase, program.(form));
                    reduced = struct();
                    for field = {'none', 'event1', 'event2'}
                        reduced.(field{1}) = PsyRATGammaDifftrtDensityReference.compile(texts.(field{1}), testCase.cmdstan, ...
                            fullfile(testCase.scratch, sprintf('build_joint_%s_%s', form, field{1})));
                    end
                    built.(form) = struct('fitted', fitted, 'reduced', reduced);
                end
                workdir = fullfile(testCase.scratch, sprintf('run_joint_%d', k));
                PsyRATGammaDifftrtDensityReference.evaluate(built.(form).fitted, data, workdir, prior, cases{k, 5});
                report = PsyRATGammaDifftrtDensityReference.modelBlockLikelihood(workdir, built.(form).reduced);
                fprintf('Joint log likelihood, %s text, design %s, %d moderator(s), analysis %d: ', ...
                    form, cases{k, 2}, cases{k, 3}, 14 + cases{k, 4});
                PsyRATGammaDifftrtCellCoordChecks.verifyModelBlock(testCase, report);
            end
        end

        function testJointBlockLeavesEveryOtherOutputUnchanged(testCase)
            % Direct evidence, from a run, that the joint log likelihood block
            % changes nothing but its own three output columns: not the
            % sampled density, not the sampler's path, and not the random
            % numbers that the existing generated quantities draw (the
            % regenerated coefficients and effects use _rng functions).
            %
            % How. The program and the same text with the delimited
            % block deleted are compiled and run by evaluate() with identical
            % data (the same data struct written by the same writer, and the
            % two data files are compared), the same seed, the same random
            % initial values (init=0.5 drawn from that seed) and the same
            % sampler settings (150 warmup and 40 sampling iterations, warmup
            % saved). The text without the block must have the SHA-256 of the
            % plain golden of commit de6d7e5, so the comparison is against the
            % program fitted before the change. Every column the two outputs share (sampler
            % columns, parameters, transformed parameters, and the existing
            % generated quantities) must then be equal value for value as
            % parsed from the CSV, at every draw, warmup included; the only
            % columns of the program that the earlier one lacks must be
            % the three new ones.
            %
            % Why exact equality is expected. The block follows every _rng call
            % and draws no random number itself, it adds nothing to target,
            % and the text before it is unchanged. So the two programs perform
            % the same floating-point operations in the model block and draw
            % the same random numbers in the same order.
            % What a failure means: the block changed something outside the
            % three columns. A column that
            % differs is named in the message.
            [first, last] = localJointDelimiters();
            text = testCase.recorded;
            at = strfind(text, [newline first newline]);
            stop = strfind(text, [newline last newline]);
            testCase.assertTrue(isscalar(at) && isscalar(stop) && at < stop, 'The program does not hold one delimited block.');
            previousText = [text(1:at) text(stop + numel(last) + 2:end)];
            % The plain golden of commit de6d7e5.
            testCase.verifyEqual(localSha256(previousText), ...
                'fa231104dbc86fd3334db306cfc5a7f213675a2e982b3995916e4c933a2f9046', ...
                'The program without its joint log likelihood block is not the program of commit de6d7e5.');
            previousModel = PsyRATGammaDifftrtDensityReference.compile(previousText, testCase.cmdstan, ...
                fullfile(testCase.scratch, 'build_without_joint'));
            [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                PsyRATGammaDifftrtDensityReference.designTable('one_missing', 1), 1);
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            seed = 20261218;
            current = fullfile(testCase.scratch, 'run_with_joint');
            earlier = fullfile(testCase.scratch, 'run_without_joint');
            PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, data, current, prior, seed);
            PsyRATGammaDifftrtDensityReference.evaluate(previousModel, data, earlier, prior, seed);
            testCase.assertEqual(fileread(fullfile(current, 'data.R')), fileread(fullfile(earlier, 'data.R')), ...
                'The two runs did not read the same data file.');
            [names, x] = PsyRATGammaDifftrtDensityReference.readDraws(fullfile(current, 'draws.csv'));
            [namesBefore, xBefore] = PsyRATGammaDifftrtDensityReference.readDraws(fullfile(earlier, 'draws.csv'));
            added = {'joint_log_lik', 'joint_log_lik_event.1', 'joint_log_lik_event.2'};
            % The columns: the earlier program's, in the same order, plus the three new ones.
            testCase.verifyEqual(names(~ismember(names, added)), namesBefore, ...
                'Apart from the three joint log likelihood columns, the two programs do not write the same columns in the same order.');
            testCase.verifyEqual(sort(names(ismember(names, added))), sort(added), 'The three joint log likelihood columns are not all written.');
            testCase.assertEqual(size(x, 1), size(xBefore, 1), 'The two runs wrote different numbers of draws.');
            [shared, here, before] = intersect(names, namesBefore, 'stable');
            sampler = {'lp__', 'accept_stat__', 'stepsize__', 'treedepth__', 'n_leapfrog__', 'divergent__', 'energy__'};
            testCase.verifyTrue(all(ismember(sampler, shared)), 'The sampler columns are not among the compared columns.');
            a = x(:, here); b = xBefore(:, before);
            same = (a == b) | (isnan(a) & isnan(b));
            differing = shared(~all(same, 1));
            fprintf(['Outputs with and without the joint log likelihood block: %d columns (%d of them sampler columns) ' ...
                'compared over %d draws, warmup included; %d columns differ; largest difference %.3g\n'], ...
                numel(shared), nnz(ismember(shared, sampler)), size(x, 1), numel(differing), ...
                max(abs(a - b), [], 'all'));
            testCase.verifyEmpty(differing, sprintf('Columns that differ between the two runs (first 10): %s', ...
                strjoin(differing(1:min(end, 10)), ', ')));
        end

        function testEarlierConstantsGiveTheStageFiveDensity(testCase)
            % The tie to the archived evidence. With the earlier occasion-SD
            % core (two lines) and the earlier fixed centers supplied as data,
            % the program must have the density of the stage-5 prior,
            % the one under which the stage-5 fixture and the prototype
            % fixture are tested against the same reference.
            [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                PsyRATGammaDifftrtDensityReference.designTable('one_missing', 1), 1);
            data.mu_prior_center = [1.70475; 1.70475];
            data.log_sigma_prior_center = [0.606136; 0.606136];
            code = testCase.recorded;
            lines = {'sd_occ ~ normal(0, 0.15);', 'sd_occ ~ student_t(3, 0, 0.35);'; ...
                'vector[2] sd_occ_scale = rep_vector(0.15, 2);', 'vector[2] sd_occ_scale = rep_vector(0.35, 2);'};
            for k = 1:size(lines, 1)
                testCase.assertNumElements(strfind(code, [newline lines{k, 1} newline]), 1);
                code = strrep(code, [newline lines{k, 1} newline], [newline lines{k, 2} newline]);
            end
            built = PsyRATGammaDifftrtDensityReference.compile(code, testCase.cmdstan, fullfile(testCase.scratch, 'build_earlier'));
            prior = PsyRATGammaDifftrtDensityReference.stageFivePrior();
            prior.coordinates = 'cell'; prior.cell_origin = 'centers';
            report = PsyRATGammaDifftrtDensityReference.evaluate(built, data, ...
                fullfile(testCase.scratch, 'run_earlier'), prior, 20261209);
            fprintf('Cell-coordinate program under the stage-5 prior: ');
            testCase.verifyTrue(report.has_joint, 'The program does not save the joint log likelihood of the scores.');
            PsyRATGammaDifftrtCellCoordChecks.verifyIdentity(testCase, report);
            % The earlier constants must reach CmdStan unchanged by the data writer.
            d = PsyRATGammaDifftrtDensityReference.readDesign(fullfile(testCase.scratch, 'run_earlier', 'data.R'));
            testCase.verifyEqual(d.center, prior.center, 'The earlier constants change in transport.');
        end

        function testDataWithOtherInteractionIndicesAreRejected(testCase)
            % Two rows of one person-by-occasion cell given different OID
            % levels, and two trial-by-occasion cells merged into one TO
            % level: the program must refuse both when it reads the data.
            [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                PsyRATGammaDifftrtDensityReference.designTable('one_missing', 1), 1);
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            split = data;
            rows = find(data.OID == data.OID(1));
            testCase.assertGreaterThan(numel(rows), 1);
            split.NOID = data.NOID + 1; split.OID(rows(end)) = split.NOID;
            merged = data;
            other = find(data.TO ~= data.TO(1), 1);
            merged.TO(merged.TO == data.TO(other)) = data.TO(1);
            cases = {'run_split_oid', split; 'run_merged_to', merged};
            for k = 1:size(cases, 1)
                try
                    PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, cases{k, 2}, ...
                        fullfile(testCase.scratch, cases{k, 1}), prior, 1);
                    testCase.verifyFail(sprintf('Data with changed interaction indices were accepted (%s).', cases{k, 1}));
                catch err
                    % The failure must be the program's own rejection, not an unrelated one.
                    testCase.verifyEqual(err.identifier, 'densityReference:command');
                    testCase.verifySubstring(err.message, 'The cell coordinates require OID and TO to number the observed');
                end
            end
            % The unchanged data are accepted by the same compiled program.
            report = PsyRATGammaDifftrtDensityReference.evaluate(testCase.model, data, ...
                fullfile(testCase.scratch, 'run_unchanged_indices'), prior, 1);
            testCase.verifyLessThan(report.excess, PsyRATGammaDifftrtCellCoordChecks.Limit);
        end

        function testRegeneratedEffectsFollowTheirConditionalLaw(testCase)
            % Columns: design, moderators, analysis, seed, SDs of the state
            % (empty = the state as the short run left it).
            comparable = PsyRATGammaDifftrtCellCoordChecks.comparableSds();
            cases = { ...
                'one_missing', 1, 1, 20261211, []; ...
                'one_missing', 1, 1, 20261212, comparable; ...
                'two_missing', 2, 2, 20261213, comparable};
            prior = PsyRATGammaDifftrtDensityReference.cellPrior();
            for k = 1:size(cases, 1)
                [~, data] = PsyRATGammaDifftrtDensityReference.emit( ...
                    PsyRATGammaDifftrtDensityReference.designTable(cases{k, 1}, cases{k, 2}), cases{k, 3});
                report = PsyRATGammaDifftrtDensityReference.regenerated(testCase.model, data, ...
                    fullfile(testCase.scratch, sprintf('regenerated_%d', k)), prior, cases{k, 4}, 8000, cases{k, 5});
                fprintf('Regenerated effects, design %s, %d moderator(s): ', cases{k, 1}, cases{k, 2});
                PsyRATGammaDifftrtCellCoordChecks.verifyRegenerated(testCase, report);
            end
        end
    end
end

function [first, last] = localJointDelimiters()
% The comment lines that delimit the joint log likelihood block.
first = '// BEGIN joint log likelihood of the scores';
last = '// END joint log likelihood of the scores';
end

function digest = localSha256(text)
% Lower-case hexadecimal SHA-256 digest of an ASCII text, as shasum -a 256 prints
% it. Same construction as tests/helpers/G125VarcompFixture.m.
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(uint8(text(:)), 'int8'));
digest = lower(sprintf('%02x', typecast(md.digest(), 'uint8')));
end
