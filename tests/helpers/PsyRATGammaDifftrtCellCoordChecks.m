classdef PsyRATGammaDifftrtCellCoordChecks
    % Shared pieces of the integration tests of the program of the recorded fits of
    % Gamma analyses 15/16 (TestGammaDifftrtCellCoordIdentity and
    % TestGammaDifftrtCellCoordControls): the acceptance rules for a report of
    % the dense reference, and the construction of one-statement wrong variants.
    %
    % Acceptance rules. The limits are the constant properties below, so that
    % the tests of the program and the controls on wrong programs read the same
    % numbers.
    %   density      report.excess below Limit (the allowance of the reference
    %                class is 1e-9 + 1e-14 * condition number at a draw)
    %   conditional  report.conditional below Limit (same allowance)
    %   recovery     report.recovery below Exact
    %   saved        report.saved below Exact
    %   copies       report.copies equal to zero (the coefficient outputs are
    %                assignments of entries of B and of its reported moments)
    %   joint        when the program saves the joint log likelihood of the
    %                scores: its total and its two event values against the
    %                reference below Limit in units of the joint allowance
    %                (the allowance of the reference class at that draw plus
    %                JointRelative times the absolute reference total), and
    %                the total equal to the sum of the event values exactly
    %   model block  the same saved values against the likelihood term of the
    %                model block (PsyRATGammaDifftrtDensityReference.modelBlockLikelihood)
    %                below Limit in units of JointRelative times the absolute
    %                total, and the two event selections adding up to the
    %                total within the same allowance
    %   regenerated  largest standardized error of a sample mean and of a sample
    %                covariance below Regenerated standard errors. With 8,000
    %                independent draws and about 1,000 compared entries, a
    %                correct program exceeds 5 with probability below 0.001
    %                (normal tail 5.7e-7 per entry); the seeds are fixed, so
    %                the outcome is reproducible.
    % A control passes when the check named for it fails with a margin: a
    % density, conditional-moment or joint log likelihood error above Margin
    % times its allowance, a
    % recovery error above RecoveryControl, a repeated-draw error above
    % Regenerated standard errors. The margins are wider than the limits so that
    % a control cannot pass on a borderline value.
    %
    % Resolution of the repeated-draw check. It is a statistical comparison. A
    % variance wrong by 10% is 6.3 standard errors away on average with 8,000
    % draws (0.10 * sqrt(8000/2)); one such entry alone falls below 5 standard
    % errors in roughly one seed in eight, and an error that changes a
    % conditional variance by less than about 8%, or a conditional mean by less
    % than about 0.06 of its SD, passes. Whether a wrong term is that large
    % depends on the state: a level mean has the variance of one level divided
    % by the number of levels, so the level mean of the person-by-trial effects
    % (about 30 levels in the test designs) is immaterial unless that SD is
    % several times the others. comparableSds() therefore sets the SDs so that
    % every term of the regenerated splits has a variance of comparable size at
    % the state. An error in a term that is immaterial at a state is, by the
    % same arithmetic, immaterial for the draws reported at that state.
    % SDs of comparable size are not enough when a person effect correlates
    % strongly with the log residual SD of the same person: the log SD then fixes
    % most of the split, and a wrong divisor of the mean occasion interaction
    % changes the compared variances by only about 2%. For that reason the same
    % effects are also compared on the same random numbers:
    %
    %   same numbers one state, one set of random numbers: the conditional mean
    %                and covariance solved from the draws and the numbers behind
    %                them (PsyRATGammaDifftrtDensityReference.regeneratedMap)
    %                against dense conditioning, below Limit in units of the
    %                same allowance as the conditional moments of the
    %                coefficients. No Monte Carlo error enters. A control
    %                passes above Margin times the allowance.

    properties (Constant)
        Limit = 1                % density and conditional moments, in units of the allowance
        Exact = 1e-9             % recovery and saved totals, absolute
        Regenerated = 5          % repeated draws, in standard errors
        SmallestSd = 1e-4        % every compared regenerated quantity must vary at least this much
        MapDraws = 300           % draws of the comparison on the same random numbers (44 to 64 numbers per draw)
        Margin = 10              % controls: density, conditional moments and joint log likelihood, in units of the allowance
        RecoveryControl = 1e-4   % controls: recovery error, absolute
        % Joint log likelihood: allowed error relative to the absolute total
        % (floored at 1). The saved values are sums of one Gamma log density
        % per score (69 to 126 rows in the test designs of
        % PsyRATGammaDifftrtDensityReference.designTable), each a few units in
        % size, formed in double precision row by row, while the model block
        % calls gamma_lpdf on the whole vector or on slices (reduce_sum). The
        % row terms agree up to rounding (the generated quantities rebuild the
        % predictor on doubles, the model block on autodiff variables, and
        % Stan does not guarantee the two code paths to agree bit for bit),
        % and the order of summation differs. Reordering the sum alone moves
        % it by at most about the number of rows times the machine epsilon
        % (2.2e-16) times the sum of the absolute terms: below 3e-14 of that
        % sum here. The comparisons add two further rounding effects: log_prob
        % maps each draw to the unconstrained space and back (a few units in
        % the last place per parameter), and the model-block value is a
        % difference of two log densities that are larger than the
        % likelihood. 1e-10 leaves more than two orders of magnitude for
        % those, while every control error is expected to be of the order of
        % the per-event totals (tens of units). Observed in the live run of
        % 2026-11-19 (190 draws per case, warmup draws included): largest
        % errors 1.4e-12 to 3.9e-12 on totals of 156 to 450, at most 2e-4 of
        % the allowance, against the model block; 3.9e-12 against the
        % reference; the two wrong variants of the controls at about 2.6e9
        % times the allowance. Every test prints the observed errors.
        % Assumption: the absolute total is close
        % to the sum of the absolute terms, which holds when nearly all terms
        % share a sign (a Gamma density below 1 at the score, as with
        % residual SDs well above 0.4). A total near zero would make this
        % relative allowance too strict; the tests print the totals.
        JointRelative = 1e-10
    end

    methods (Static)
        function sd = comparableSds()
            % SDs for the state of the repeated-draw check, chosen so that the
            % terms of the regenerated splits have variances of comparable size
            % in the test designs (6 participants, 2 or 3 occasions, 5 trial
            % levels, about 30 person-by-trial levels). Variances in event 1,
            % for three occasions:
            %   person effect                              0.4^2                 = 0.160
            %   row mean of the person-by-occasion grid    0.5^2 / 3             = 0.083
            %   level mean of the trial totals             (0.3^2 + 0.5^2/3) / 5 = 0.035
            %   level mean of the occasion effects         0.3^2 / 3             = 0.030
            %   level mean of the person-by-trial effects  1.0^2 / 30            = 0.033
            %   occasion effect                            0.3^2                 = 0.090
            %   column mean of the person-by-occasion grid 0.5^2 / 6             = 0.042
            %   column mean of the trial-by-occasion grid  0.5^2 / 5             = 0.050
            % The person-by-trial SD is larger than the others for that reason.
            sd = struct('id', [0.4 0.35 0.3 0.25], 'occ', [0.3 0.25], 'oid', [0.5 0.6], 'to', [0.5 0.45], ...
                'trl', [0.3 0.35], 'tid', [1.0 0.9]);
        end

        function variants = regenerationVariants()
            % Wrong variants of the random part of the regenerated person and
            % occasion effects. Columns: what is wrong, the statement, its
            % replacement, which occurrence, and the check that decides in
            % TestGammaDifftrtCellCoordControls ('repeated' draws or the 'same'
            % random numbers).
            variants = { ...
                'scale of the mean occasion interaction of a person', ...
                    'matrix[2,2] interaction_mean_L=diag_pre_multiply(sd_oid,L_oid)/sqrt(NOCC);', ...
                    'matrix[2,2] interaction_mean_L=diag_pre_multiply(sd_oid,L_oid)/sqrt(NSUB);', 'only', 'same'; ...
                'conditioning of the mean occasion interaction on the person total', ...
                    'interaction_mean += (S_oid/NOCC)*gap[1:2];', 'interaction_mean += 0*gap[1:2];', 'only', 'repeated'; ...
                'level means removed from the person effects', ...
                    'row_vector[4] level_means=[v[DCOEF+1]+v[DCOEF+3]+v[DCOEF+5],v[DCOEF+2]+v[DCOEF+4]+v[DCOEF+6],0,0];', ...
                    'row_vector[4] level_means=[v[DCOEF+1]+v[DCOEF+3],v[DCOEF+2]+v[DCOEF+4],0,0];', 'only', 'repeated'; ...
                'conditioning of the occasion effects on the occasion totals', ...
                    'h_effect[i]=(effect+S_occ*gap)'';', 'h_effect[i]=effect'';', 'only', 'repeated'; ...
                'scale of the column means of the trial-by-occasion grid', ...
                    'matrix[2,2] to_column_L=diag_pre_multiply(sd_to,L_to)/sqrt(NTRL);', ...
                    'matrix[2,2] to_column_L=diag_pre_multiply(sd_to,L_to);', 'only', 'repeated'; ...
                'level mean of the occasion effects', ...
                    'r_occ=zero_sum(h_effect)+rep_matrix([v[DCOEF+3],v[DCOEF+4]],NOCC);', ...
                    'r_occ=zero_sum(h_effect)+rep_matrix([v[DCOEF+1],v[DCOEF+2]],NOCC);', 'only', 'repeated'; ...
                'covariance of the occasion totals in the split of the occasion effects', ...
                    'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;', 'matrix[2,2] S_occ_total=S_occ+S_oid/NSUB;', 'gq', 'repeated'};
        end

        function verifyMapIsExact(testCase, report)
            % Conditions under which regeneratedMap has no Monte Carlo error.
            exact = PsyRATGammaDifftrtCellCoordChecks.Exact;
            testCase.verifyLessThan(report.same, exact, 'Saving the random numbers changed the regenerated effects.');
            testCase.verifyLessThan(report.linear, exact, ...
                'The regenerated effects are not a linear function of the saved random numbers.');
            testCase.verifyLessThan(report.state, 1e-8, 'The sampled coordinates moved between the repeated draws.');
        end

        function verifyIdentity(testCase, report)
            limit = PsyRATGammaDifftrtCellCoordChecks.Limit; exact = PsyRATGammaDifftrtCellCoordChecks.Exact;
            fprintf(['deviation %.3g (%.3g of the allowance) over %d draws, %d coordinates, log-density range %.1f; ' ...
                'conditional moments %.3g of the allowance; recovery %.3g; saved totals %.3g; coefficient copies %.3g\n'], ...
                report.deviation, report.excess, report.ndraws, report.ncoordinates, report.lp_range, ...
                report.conditional, report.recovery, report.saved, report.copies);
            testCase.verifyLessThan(report.excess, limit, 'The log density differs from the dense reference by more than a constant.');
            testCase.verifyGreaterThanOrEqual(nnz(report.condition < 1e6), 30, 'Too few well-conditioned draws to test the identity sharply.');
            % The draws must exercise the identity: the log density and the SDs have to vary.
            testCase.verifyGreaterThan(report.lp_range, 10, 'The draws do not span enough of the log density.');
            testCase.verifyTrue(all(report.sd_range(2, :) > 3 * report.sd_range(1, :)), 'An SD block barely varies across the draws.');
            testCase.verifyGreaterThanOrEqual(report.ndraws, 40);
            testCase.verifyLessThan(report.conditional, limit, 'The reported conditional coefficient moments differ from dense Gaussian conditioning.');
            testCase.verifyLessThan(report.recovery, exact, 'The regenerated person log-SD effects do not reproduce the sampled totals.');
            testCase.verifyLessThan(report.saved, exact, 'The saved cell or person totals are not the ones rebuilt from the sampled coordinates.');
            testCase.verifyEqual(report.copies, 0, 'A coefficient output is not the entry of B, or of its conditional moments, that it is stated to be.');
            % The saved joint log likelihood of the scores, when the program
            % saves it. The comparison has no free constant: a wrong predictor
            % in the generated quantities (a dropped or doubled term, a wrong
            % covariance, a wrong scale) moves the total; a wrong event
            % assignment moves the event values while the total may stay
            % right, which is why both are checked.
            % Whether the program saves it is read from report.has_joint, not
            % from report.joint, so that a NaN saved value cannot turn the
            % check off.
            if isfield(report, 'has_joint') && report.has_joint
                [jointTotal, jointEvent] = PsyRATGammaDifftrtCellCoordChecks.referenceJointExcess(report);
                fprintf(['    joint log likelihood against the reference: total %.3g, events %.3g of the allowance ' ...
                    '(largest errors %.3g and %.3g; largest absolute total %.4g); total minus sum of events %.3g; ' ...
                    '%d of %d compared draws finite\n'], ...
                    jointTotal, jointEvent, report.joint_total, report.joint_event, ...
                    max(abs(report.joint_reference(:, 1))), report.joint_exact, report.joint_nfinite, report.ndraws);
                testCase.verifyEmpty(report.joint_nonfinite, sprintf(['The saved joint log likelihood or its reference ' ...
                    'value is not finite at draw rows %s of draws.csv.'], mat2str(report.joint_nonfinite(:)')));
                testCase.verifyLessThan(jointTotal, limit, 'The saved joint log likelihood differs from the reference likelihood.');
                testCase.verifyLessThan(jointEvent, limit, 'A saved per-event log likelihood differs from the reference likelihood of that event.');
                testCase.verifyEqual(report.joint_exact, 0, 'The saved total is not the sum of the saved event values.');
            end
        end

        function [total, event] = referenceJointExcess(report)
            % Largest errors of the saved joint log likelihood (total, and the
            % two event values) against the dense reference, in units of the
            % joint allowance at each draw: the allowance of the reference
            % class, 1e-9 + 1e-14 * condition number (report.allowance), for
            % the reference's own dense algebra in rebuilding the predictor,
            % plus JointRelative times the absolute reference total for the
            % summation order. NaN when the program does not save the values,
            % and NaN when any compared draw has a non-finite error
            % ('includenan'), so that such a draw fails every comparison
            % instead of dropping out of the maximum.
            total = NaN; event = NaN;
            if ~isfield(report, 'has_joint') || ~report.has_joint, return; end
            allowance = report.allowance(:) + PsyRATGammaDifftrtCellCoordChecks.JointRelative ...
                * max(1, abs(report.joint_reference(:, 1)));
            total = max(report.joint_errors(:, 1) ./ allowance, [], 'includenan');
            event = max(max(report.joint_errors(:, 2:3), [], 2, 'includenan') ./ allowance, [], 'includenan');
        end

        function [total, event, split] = modelJointExcess(report)
            % Largest errors of the saved joint log likelihood against the
            % likelihood term of the model block (a report of
            % PsyRATGammaDifftrtDensityReference.modelBlockLikelihood), in units
            % of JointRelative times the absolute model-block total at each
            % draw. The two sides do not start from identical parameter values
            % and do not use identical operations: the saved values come from
            % the draw as sampled, while log_prob maps the draw (written with
            % 18 significant digits) to the unconstrained space and back; the
            % model block evaluates on autodiff variables and calls gamma_lpdf
            % on the whole vector or through reduce_sum, the generated
            % quantities on doubles row by row. Both sides are CmdStan's own
            % arithmetic, however, and neither goes through the dense
            % covariance algebra of the reference, whose error grows with the
            % condition number; so this allowance has no condition-number term.
            % The empirical basis for leaving it out: in the live run of
            % 2026-11-19 (190 draws per case, warmup draws included, plain and
            % threaded text, one and two moderators) the largest error was
            % 1.4e-12 to 3.9e-12 on totals of 156 to 450, at most 2e-4 of this
            % allowance.
            % SPLIT is the error with which the two event values of the model
            % block add up to its total, in the same units. A non-finite value
            % at any row makes the result NaN ('includenan'), so it fails every
            % comparison a caller makes instead of dropping out of the maximum;
            % verifyModelBlock and the controls also name those rows.
            allowance = PsyRATGammaDifftrtCellCoordChecks.JointRelative * max(1, abs(report.model(:, 1)));
            total = max(report.error(:, 1) ./ allowance, [], 'includenan');
            event = max(max(report.error(:, 2:3), [], 2, 'includenan') ./ allowance, [], 'includenan');
            split = max(report.split ./ allowance, [], 'includenan');
        end

        function verifyModelBlock(testCase, report)
            % The saved joint log likelihood is the likelihood term of the
            % model block: in total, per event, at every draw.
            limit = PsyRATGammaDifftrtCellCoordChecks.Limit;
            [total, event, split] = PsyRATGammaDifftrtCellCoordChecks.modelJointExcess(report);
            fprintf(['%d draws (%d finite): saved against model block, total %.3g and events %.3g of the allowance ' ...
                '(largest errors %.3g and %.3g; absolute totals from %.4g to %.4g); event split of the model block %.3g ' ...
                'of the allowance; saved total minus sum of saved events %.3g\n'], ...
                report.ndraws, report.nfinite, total, event, max(report.error(:, 1), [], 'includenan'), ...
                max(report.error(:, 2:3), [], 'all', 'includenan'), ...
                min(abs(report.model(:, 1))), max(abs(report.model(:, 1))), split, report.exact);
            % Every row is used, warmup included. A non-finite saved value or
            % log density is a failure, named by its rows, not a dropped row.
            testCase.verifyEmpty(report.nonfinite, sprintf(['A saved joint log likelihood or a log density is not ' ...
                'finite at draw rows %s of draws.csv.'], mat2str(report.nonfinite(:)')));
            testCase.verifyLessThan(split, limit, ['The two event selections of the reduced programs do not add up to ' ...
                'the likelihood of all scores; the test programs, not the saved values, are wrong.']);
            testCase.verifyLessThan(total, limit, 'The saved joint log likelihood is not the likelihood term of the model block.');
            testCase.verifyLessThan(event, limit, 'A saved per-event log likelihood is not the likelihood of that event in the model block.');
            testCase.verifyEqual(report.exact, 0, 'The saved total is not the sum of the saved event values.');
            testCase.verifyGreaterThanOrEqual(report.ndraws, 40);
        end

        function texts = likelihoodVariants(testCase, text)
            % Three programs that differ from TEXT in the likelihood statement
            % of the model block only, for modelBlockLikelihood:
            %   texts.none     the statement removed
            %   texts.event1   the likelihood of the rows of event 1 only
            %   texts.event2   the likelihood of the rows of event 2 only
            % The statement is the plain one or the threaded one (reduce_sum);
            % exactly one of them must occur, exactly once. The event versions
            % select the rows with the event indicator of that event
            % (meas1 or meas2, both data) and call gamma_lpdf on the selected
            % rows in one vectorized call, with the shape and rate of the
            % plain statement, on the model block's own mu and nu. They do not
            % reuse the row loop of the generated quantities.
            plainStatement = 'target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);';
            threadedStatement = 'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);';
            hasPlain = contains(text, plainStatement); hasThreaded = contains(text, threadedStatement);
            testCase.assertTrue(xor(hasPlain, hasThreaded), 'Expected exactly one of the two likelihood statements.');
            statement = plainStatement;
            if hasThreaded, statement = threadedStatement; end
            texts.none = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, text, statement, ...
                '// likelihood statement removed for the test', 'only');
            kept = 'rows_kept[1:n_kept]';
            for e = 1:2
                restricted = sprintf(['{\n' ...
                    '  // Test variant: the likelihood of the rows of event %d only.\n' ...
                    '  array[NOBS] int rows_kept;\n' ...
                    '  int n_kept = 0;\n' ...
                    '  for (n in 1:NOBS) if (meas%d[n] == 1) { n_kept += 1; rows_kept[n_kept] = n; }\n' ...
                    '  target += gamma_lpdf(meas[%s] | 0.5 * nu[%s], (0.5 * nu[%s]) ./ mu[%s]);\n' ...
                    '}'], e, e, kept, kept, kept, kept);
                texts.(sprintf('event%d', e)) = PsyRATGammaDifftrtCellCoordChecks.variant(testCase, text, statement, restricted, 'only');
            end
        end

        function verifyRegenerated(testCase, report)
            limit = PsyRATGammaDifftrtCellCoordChecks.Regenerated;
            sds = struct2cell(report.sd); sds = [sds{:}];
            fprintf(['%d draws of %d quantities: means within %.2f standard errors (worst %s), covariances within %.2f ' ...
                '(worst %s); smallest reference SD %.3g; state moved by %.2g; SDs at the state from %.3g to %.3g\n'], ...
                report.ndraws, report.nquantities, report.mean_z, report.worst_mean, report.cov_z, report.worst_cov, ...
                report.smallest_sd, report.state, min(sds), max(sds));
            testCase.verifyLessThan(report.mean_z, limit, 'A regenerated effect has the wrong conditional mean.');
            testCase.verifyLessThan(report.cov_z, limit, 'Regenerated effects have the wrong conditional covariance.');
            % The draws are written with ten significant digits. A compared
            % quantity that barely varies at the state would be compared at the
            % precision of the file, not of the program.
            testCase.verifyGreaterThan(report.smallest_sd, PsyRATGammaDifftrtCellCoordChecks.SmallestSd, ...
                'A compared quantity barely varies at this state; choose a state at which every SD is material.');
            testCase.verifyLessThan(report.state, 1e-8, 'The sampled coordinates moved between the repeated draws.');
            testCase.verifyGreaterThanOrEqual(report.ndraws, 8000);
        end

        function text = variant(testCase, text, old, new, which)
            % TEXT with one occurrence of OLD replaced by NEW. WHICH states how
            % often OLD must occur and which occurrence changes:
            %   'only'   exactly once
            %   'model'  twice, the first before generated quantities (changed)
            %   'gq'     twice, the second inside generated quantities (changed)
            at = strfind(text, old);
            gq = strfind(text, 'generated quantities {');
            testCase.assertNumElements(gq, 1);
            switch which
                case 'only'
                    testCase.assertNumElements(at, 1, sprintf('The statement must occur exactly once: %s', old));
                    k = at;
                case {'model', 'gq'}
                    testCase.assertNumElements(at, 2, sprintf('The statement must occur exactly twice: %s', old));
                    testCase.assertTrue(at(1) < gq && at(2) > gq, ...
                        sprintf('Expected one occurrence before and one inside generated quantities: %s', old));
                    k = at(1 + strcmp(which, 'gq'));
                otherwise
                    error('cellCoordChecks:which', 'Unknown occurrence selector %s.', which);
            end
            text = [text(1:k - 1) new text(k + numel(old):end)];
        end
    end
end
