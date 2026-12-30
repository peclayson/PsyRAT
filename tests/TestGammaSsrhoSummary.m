classdef TestGammaSsrhoSummary < PsyRATTestBase
    % Tests of the summary of a Gamma design 21 result
    % (psyrat_gamma_ssrho_summary), of its disclosure lines
    % (psyrat_gamma_ssrho_lines) and of the dispatch to it from
    % psyrat_dynrel_summary. No CmdStan.
    %
    % The results summarized here come from the real orchestrator run on
    % the stand-in chain files of tests/helpers/PsyRATGammaSsrhoFakeFit.m.
    % Those files do not hold a posterior sample, so no number in these
    % tests says anything about the method. The tests check that the
    % summary PRESENTS a stored result faithfully: every participant's row
    % holds that participant's coefficients, the score length and interval
    % width are the ones asked for, the calibrated decision about the
    % spread of the residual correlations is made only where a cutoff
    % exists, only for draws of the CmdStan build the cutoffs were
    % calibrated with or of a build that reproduced the calibration (2.38.0),
    % and only on strict exceedance, and a fit whose stage
    % failed shows no number at all.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testACompleteResultFillsTheParticipantTable(testCase)
            [REL, R] = localRel(testCase, 'complete');
            S = psyrat_gamma_ssrho_summary(REL);

            % The struct has the layout every dynamic summary has, plus
            % the Gamma 21 record.
            testCase.verifyEqual(fieldnames(S)', {'ndim', 'dim_names', 'ci', 'marginal', 'isgamma', ...
                'isgamma_ls', 'surface_target', 'gamma_target', 'd_occasion_notice', 'copula_labels', ...
                'dod_labels', 'ssrho', 'strata'});
            testCase.verifyEqual(fieldnames(S.strata)', {'label', 'obs', 'obs_ev', 'nocc', 'z1', 'z2', ...
                'G', 'D', 'ICCg', 'ICCd', 'sige_pt', 'varcomp', 'ssrel_table', 'quaddiag', ...
                'rescov_diag', 'copula_flags', 'dod_flags'});
            testCase.verifyEqual(S.ndim, 1);
            testCase.verifyEqual(S.dim_names, {'age'});
            testCase.verifyEqual(S.ci, .95);
            testCase.verifyTrue(S.isgamma && S.isgamma_ls);
            testCase.verifyEqual(S.strata.label, 'all');

            % Participant table: the identifying columns of the result,
            % then the coefficient columns of the other dynamic designs.
            T = S.strata.ssrel_table;
            testCase.verifyEqual(T.Properties.VariableNames, {'id', 'id2', 'z1', 'trls1', 'trls2', 'trls', ...
                'gen_pt', 'gen_ll', 'gen_ul', 'dep_pt', 'dep_ll', 'dep_ul', 'iccg_pt', 'iccg_ll', 'iccg_ul', ...
                'iccd_pt', 'iccd_ll', 'iccd_ul', 'sem_gen_pt', 'sem_gen_ll', 'sem_gen_ul', ...
                'sem_dep_pt', 'sem_dep_ll', 'sem_dep_ul'});
            testCase.verifyEqual(T.id, REL.out.ssinfo{1}.id, 'Rows keep the participant labels of the result.');
            % Row r holds the coefficients of participant index r, scored
            % at the default length of 24 trial pairs: the score length the
            % feasibility study evaluated, whatever number of pairs was fitted.
            sc = psyrat_gamma_ssrho_rescore(R, 24 * ones(12, 1));
            testCase.verifyEqual([T.gen_ll, T.gen_pt, T.gen_ul], sc.q(:, :, 1)');
            testCase.verifyEqual([T.dep_ll, T.dep_pt, T.dep_ul], sc.q(:, :, 2)');
            testCase.verifyTrue(all(isfinite(T.gen_pt)) && all(isfinite(T.dep_pt)));
            % Intraclass correlations and SEM are not defined by the frozen
            % method, so they are empty and never zero.
            other = T{:, 13:24};
            testCase.verifyTrue(all(isnan(other(:))));

            % No curve over the moderator: an axis the viewer can draw and
            % NaN everywhere on it.
            testCase.verifyEqual(size(S.strata.z1), [1 25]);
            testCase.verifyEqual(S.strata.z1([1 end]), [min(R.z) max(R.z)], 'AbsTol', 1e-12);
            for name = {'G', 'D', 'ICCg', 'ICCd'}
                surf = S.strata.(name{1});
                testCase.verifyEqual(fieldnames(surf)', {'ll', 'pt', 'ul'});
                testCase.verifyTrue(all(isnan([surf.ll, surf.pt, surf.ul])));
                testCase.verifyEqual(size(surf.pt), [1 25]);
            end
            testCase.verifyEmpty(S.strata.z2);

            % The Gamma 21 record.
            r = S.ssrho;
            testCase.verifyEqual(r.status, 'complete');
            testCase.verifyEqual(r.policy_version, 'gamma21-freeze-v1');
            testCase.verifyEqual(r.retained, 64);
            testCase.verifyEqual(r.score_pairs, 24 * ones(12, 1));
            testCase.verifyEqual(r.score_pairs_source, 'default');
            % The fitted length is stored beside the scored one.
            testCase.verifyEqual(r.fitted_pairs, R.npairs);
            testCase.verifyEqual(S.strata.obs, 24);
            testCase.verifyEqual(r.unresolved, struct('G', 0, 'D', 0));
            testCase.verifyEqual(r.rho.pt, median(R.rho, 1), 'AbsTol', 1e-15);
            testCase.verifyTrue(all(r.rho.ll <= r.rho.pt & r.rho.pt <= r.rho.ul));

            % The spread row of the component table is the stored
            % detection statistic, inside its interval.
            V = S.strata.varcomp;
            testCase.verifyEqual(V.Properties.VariableNames, {'component', 'symbol', 'estimate', 'ci_lower', 'ci_upper'});
            testCase.verifyEqual(V.symbol, {'mu_h(copula)'; 'tau_h(copula)'});
            testCase.verifyEqual(V.estimate(2), R.conditional.statistic);
            testCase.verifyEqual(r.spread.statistic, R.conditional.statistic);
            testCase.verifyTrue(all(V.ci_lower < V.estimate & V.estimate < V.ci_upper));
            testCase.verifyEqual(V.estimate(1), median(R.hyper(:, 1)), 'AbsTol', 1e-15);
            % The stored record of the location row holds the same three
            % numbers as the table.
            testCase.verifyEqual([r.spread.location.ll, r.spread.location.median, r.spread.location.ul], ...
                [V.ci_lower(1), V.estimate(1), V.ci_upper(1)]);
            % Twelve participants are not the evaluated configuration.
            testCase.verifyEqual(r.spread.flag, 'not_calibrated');
            testCase.verifyTrue(isnan(r.spread.cutoff));
            % The record names the limit of the calibration, the CmdStan
            % version of the draws (the stand-in files say 2.36.0) and the
            % version the cutoffs were calibrated with.
            testCase.verifyEqual(r.spread.limits, {'configuration'});
            testCase.verifyEqual(r.spread.cmdstan_version, '2.36.0');
            testCase.verifyEqual(r.spread.calibration_cmdstan_version, '2.36.0');
        end

        function testScoreLengthAndIntervalWidthAreTheOnesAskedFor(testCase)
            [REL, R] = localRel(testCase, 'complete');
            S = psyrat_gamma_ssrho_summary(REL, 'obs', 24, 'CI', .80, 'ngrid', 7);
            sc = psyrat_gamma_ssrho_rescore(R, 24, .80);
            T = S.strata.ssrel_table;
            testCase.verifyEqual([T.gen_ll, T.gen_pt, T.gen_ul], sc.q(:, :, 1)');
            testCase.verifyEqual([T.dep_ll, T.dep_pt, T.dep_ul], sc.q(:, :, 2)');
            testCase.verifyEqual(S.strata.obs, 24);
            testCase.verifyEqual(S.ssrho.score_pairs, 24 * ones(12, 1));
            testCase.verifyEqual(S.ssrho.score_pairs_source, 'obs');
            testCase.verifyEqual(S.ci, .80);
            testCase.verifyEqual(numel(S.strata.z1), 7);
            % The default is the same 24 pairs, and says so.
            dflt = psyrat_gamma_ssrho_summary(REL, 'CI', .80, 'ngrid', 7);
            testCase.verifyEqual(dflt.strata.ssrel_table, S.strata.ssrel_table);
            testCase.verifyEqual(dflt.ssrho.score_pairs_source, 'default');
            % 'observed' scores each participant at their own number of
            % observed pairs (10 here), so the 24-pair coefficients are higher.
            base = psyrat_gamma_ssrho_summary(REL, 'CI', .80, 'obs', 'observed');
            testCase.verifyEqual(base.ssrho.score_pairs, R.npairs);
            testCase.verifyEqual(base.ssrho.score_pairs_source, 'observed');
            testCase.verifyEqual(base.strata.obs, 10);
            sc10 = psyrat_gamma_ssrho_rescore(R, R.npairs, .80);
            testCase.verifyEqual(base.strata.ssrel_table.gen_pt, sc10.q(2, :, 1)');
            testCase.verifyTrue(all(T.gen_pt > base.strata.ssrel_table.gen_pt));
            % The word may arrive as typed in the viewer: any letter case,
            % blanks around it, or a string.
            for typed = {' Observed ', "observed", 'OBSERVED'}
                testCase.verifyTrue(isequaln(psyrat_gamma_ssrho_summary(REL, 'CI', .80, 'obs', typed{1}), base));
            end
            % The spread statistic does not depend on either option; its
            % interval follows the width.
            testCase.verifyEqual(S.ssrho.spread.statistic, base.ssrho.spread.statistic);
            wide = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyTrue(wide.ssrho.spread.ll < S.ssrho.spread.ll && wide.ssrho.spread.ul > S.ssrho.spread.ul);
            % Options of the general dynamic summary are accepted.
            same = psyrat_gamma_ssrho_summary(REL, 'CI', .80, 'marginal', 0, 'reltype', 3, 'nocc', []);
            testCase.verifyTrue(isequaln(same, psyrat_gamma_ssrho_summary(REL, 'CI', .80)));
            % A score length is a whole number of pairs, at least one: the
            % rounding rule of the other dynamic designs.
            near = psyrat_gamma_ssrho_summary(REL, 'obs', 23.6, 'CI', .80, 'ngrid', 7);
            testCase.verifyTrue(isequaln(near, S));
            tiny = psyrat_gamma_ssrho_summary(REL, 'obs', 0.2);
            testCase.verifyEqual(tiny.ssrho.score_pairs, ones(12, 1));
            testCase.verifyEqual(tiny.strata.obs, 1);
            % Empty text, as a character row or a string, is the default,
            % as [] is.
            dflt = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyEqual(dflt.ssrho.score_pairs_source, 'default');
            for empty = {'', ""}
                testCase.verifyTrue(isequaln(psyrat_gamma_ssrho_summary(REL, 'obs', empty{1}), dflt), ...
                    class(empty{1}));
            end

            bad = {{'obs', [10 12]}, 'psyrat_gamma_ssrho:summaryObs'
                {'obs', 0},          'psyrat_gamma_ssrho:summaryObs'
                {'obs', -5},         'psyrat_gamma_ssrho:summaryObs'
                {'obs', NaN},        'psyrat_gamma_ssrho:summaryObs'
                {'obs', 3 + 4i},     'psyrat_gamma_ssrho:summaryObs'
                {'obs', true},       'psyrat_gamma_ssrho:summaryObs'
                {'obs', 'ten'},      'psyrat_gamma_ssrho:summaryObs'
                {'obs', 'observe'},  'psyrat_gamma_ssrho:summaryObs'
                {'obs', {'observed'}}, 'psyrat_gamma_ssrho:summaryObs'
                {'obs', ["observed" "observed"]}, 'psyrat_gamma_ssrho:summaryObs'
                {'obs', Inf},        'psyrat_gamma_ssrho:summaryObs'
                {'CI', 1},           'psyrat_gamma_ssrho:summaryCI'
                {'CI', 0},           'psyrat_gamma_ssrho:summaryCI'
                {'ngrid', 1},        'psyrat_gamma_ssrho:summaryGrid'};
            for k = 1:size(bad, 1)
                testCase.verifyError(@() psyrat_gamma_ssrho_summary(REL, bad{k, 1}{:}), bad{k, 2}, ...
                    sprintf('case %d', k));
            end
        end

        function testTheDefaultScoreLengthIsTwentyFourPairsAtEveryFittedLength(testCase)
            % The feasibility study fitted 24 or 40 pairs and scored a
            % future difference of 24 pairs in both arms, so 24 is the
            % default whatever was fitted. A record whose participants have
            % 40 pairs each stands in for a 40-pair fit: the scorer reads
            % the stored draws, and the fitted count enters only through
            % 'observed' and the stated fitted length.
            [REL, R] = localRel(testCase, 'complete');
            R.npairs(:) = 40;
            REL.out.ssrho = {R};
            REL.out.ssinfo{1}.trls1(:) = 40;
            REL.out.ssinfo{1}.trls2(:) = 40;
            S = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyEqual(S.ssrho.score_pairs, 24 * ones(12, 1));
            testCase.verifyEqual(S.ssrho.score_pairs_source, 'default');
            testCase.verifyEqual(S.ssrho.fitted_pairs, 40 * ones(12, 1));
            testCase.verifyEqual(S.strata.obs, 24);
            sc = psyrat_gamma_ssrho_rescore(R, 24);
            testCase.verifyEqual(S.strata.ssrel_table.gen_pt, sc.q(2, :, 1)');
            lines = psyrat_gamma_ssrho_lines(S);
            testCase.verifySubstring(lines{2}, ['Score length: n = 24 trial pairs for every participant ' ...
                '(the default). Fitted length: 40 complete trial pairs per participant.']);
            % Each participant's observed length is still available.
            O = psyrat_gamma_ssrho_summary(REL, 'obs', 'observed');
            testCase.verifyEqual(O.ssrho.score_pairs, 40 * ones(12, 1));
            testCase.verifyEqual(O.strata.obs, 40);
            testCase.verifyTrue(all(O.strata.ssrel_table.gen_pt > S.strata.ssrel_table.gen_pt));
            % The component table: its two rows come from the fit, but the
            % shared builder writes the score length into its n_trials
            % column (24 here, for a 40-pair fit). Its lines name the fitted
            % length and say what that column holds.
            T = psyrat_dynrel_varcomp_concat(S);
            testCase.verifyEqual(T.n_trials, [24; 24]);
            comp = psyrat_gamma_ssrho_lines(S, 'components');
            testCase.verifyTrue(any(contains(comp, ['Both rows were estimated from 40 complete trial ' ...
                'pairs per participant and do not depend on the score length; the n_trials column of a ' ...
                'saved component table gives the score length of the participant table'])), ...
                strjoin(comp', ' | '));
        end

        function testTheGeneralSummaryHandsAGamma21ResultToItsOwnSummary(testCase)
            REL = localRel(testCase, 'complete');
            want = psyrat_gamma_ssrho_summary(REL, 'CI', .90, 'obs', 24);
            got = psyrat_dynrel_summary(REL, 'CI', .90, 'obs', 24);
            testCase.verifyTrue(isequaln(got, want));
            % 'observed' reaches it too; the general summary does not read it.
            want = psyrat_gamma_ssrho_summary(REL, 'obs', 'observed');
            testCase.verifyTrue(isequaln(psyrat_dynrel_summary(REL, 'obs', 'observed'), want));
            % A result whose stage failed takes the same route. It must not
            % reach the branches written for the Gaussian design, which
            % share its analysis name.
            REL = localRel(testCase, 'margins_failed');
            testCase.verifyTrue(isequaln(psyrat_dynrel_summary(REL), psyrat_gamma_ssrho_summary(REL)));
        end

        function testAFitWhoseStageFailedShowsNoNumber(testCase)
            for kind = {'margins_failed', 'conditional_failed'}
                [REL, R] = localRel(testCase, kind{1});
                S = psyrat_gamma_ssrho_summary(REL);
                T = S.strata.ssrel_table;
                testCase.verifyEqual(height(T), 12, kind{1});
                testCase.verifyEqual(width(T), 24, kind{1});
                values = T{:, 7:24};
                testCase.verifyTrue(all(isnan(values(:))), kind{1});
                testCase.verifyEqual(T.id, REL.out.ssinfo{1}.id, kind{1});
                % The component table is empty but still a table with the
                % usual columns, so the writers that read it do not fail.
                testCase.verifyEqual(size(S.strata.varcomp), [0 5], kind{1});
                testCase.verifyEqual(S.strata.varcomp.Properties.VariableNames, ...
                    {'component', 'symbol', 'estimate', 'ci_lower', 'ci_upper'}, kind{1});
                testCase.verifyEqual(S.ssrho.status, kind{1});
                testCase.verifyEqual(S.ssrho.message, R.message, kind{1});
                testCase.verifyNotEmpty(S.ssrho.message, kind{1});
                testCase.verifyEqual(S.ssrho.spread.flag, 'unavailable', kind{1});
                testCase.verifyTrue(isnan(S.ssrho.spread.statistic), kind{1});
                % No statistic, so no limit of a decision is named.
                testCase.verifyEqual(S.ssrho.spread.limits, cell(1, 0), kind{1});
                testCase.verifyEqual(S.ssrho.retained, 0, kind{1});
                testCase.verifyTrue(all(isnan(S.ssrho.rho.pt)), kind{1});

                lines = psyrat_gamma_ssrho_lines(S);
                testCase.verifyEqual(size(lines), [1 1], kind{1});
                testCase.verifySubstring(lines{1}, 'Estimand: none reported', kind{1});
                testCase.verifySubstring(lines{1}, R.message, kind{1});
                lines = psyrat_gamma_ssrho_lines(REL);
                testCase.verifyTrue(any(contains(lines, 'No participant correlation, G or D is stored')), kind{1});
                testCase.verifyFalse(any(contains(lines, 'Population spread')), kind{1});
                testCase.verifyFalse(any(contains(lines, 'Retained draws')), kind{1});

                % The message of a failed chain holds its last console
                % lines, one per line. Each line that shows it, from a
                % summary or from the stored result, puts it on one line.
                multi = sprintf('first console line\n  second line\r\nthird');
                flat = 'first console line second line third';
                S2 = S;
                S2.ssrho.message = multi;
                one = psyrat_gamma_ssrho_lines(S2);
                testCase.verifyEqual(size(one), [1 1], kind{1});
                testCase.verifyFalse(contains(one{1}, {newline, char(13)}), kind{1});
                testCase.verifySubstring(one{1}, flat, kind{1});
                REL2 = REL;
                REL2.out.ssrho{1}.message = multi;
                stored = psyrat_gamma_ssrho_lines(REL2);
                stored = stored(contains(stored, 'No participant correlation, G or D is stored'));
                testCase.verifyNumElements(stored, 1, kind{1});
                testCase.verifyFalse(contains(stored{1}, {newline, char(13)}), kind{1});
                testCase.verifySubstring(stored{1}, flat, kind{1});
            end
        end

        function testCoefficientsCannotBePrintedBesideAnotherParticipant(testCase)
            [REL, R] = localRel(testCase, 'complete');
            % Labels need not be numbers or in order: the fit's participant
            % index is the row.
            info = REL.out.ssinfo{1};
            testCase.verifyEqual(info.id(1:3), {'P-117'; 'P-003'; 'P-052'});
            S = psyrat_gamma_ssrho_summary(REL);
            % The summary scores at the default length, 24 trial pairs.
            sc = psyrat_gamma_ssrho_rescore(R, 24 * ones(12, 1));
            row = find(strcmp(S.strata.ssrel_table.id, 'P-052'));
            testCase.verifyEqual(row, 3);
            testCase.verifyEqual(S.strata.ssrel_table.gen_pt(row), sc.q(2, 3, 1));

            % A participant table that is not in the fit's order, or that
            % describes other data, is refused.
            swapped = REL; swapped.out.ssinfo{1} = info([2 1 3:12], :);
            fewer = REL; fewer.out.ssinfo{1} = info(1:11, :);
            counts = REL; counts.out.ssinfo{1}.trls1(4) = 9;
            counts2 = REL; counts2.out.ssinfo{1}.trls2(4) = 9;
            moderator = REL; moderator.out.ssinfo{1}.z1(6) = info.z1(6) + 1e-6;
            % The participant index alone out of order, every other column
            % in place.
            index = REL; index.out.ssinfo{1}.id2([1 2]) = info.id2([2 1]);
            two = REL; two.out.ssrho = {R, R};
            none = REL; none.out = rmfield(REL.out, 'ssrho');
            cases = {swapped, 'psyrat_gamma_ssrho:summaryMapping'
                fewer,     'psyrat_gamma_ssrho:summaryMapping'
                counts,    'psyrat_gamma_ssrho:summaryMapping'
                counts2,   'psyrat_gamma_ssrho:summaryMapping'
                moderator, 'psyrat_gamma_ssrho:summaryMapping'
                index,     'psyrat_gamma_ssrho:summaryMapping'
                two,       'psyrat_gamma_ssrho:summaryInput'
                none,      'psyrat_gamma_ssrho:summaryInput'};
            for k = 1:size(cases, 1)
                testCase.verifyError(@() psyrat_gamma_ssrho_summary(cases{k, 1}), cases{k, 2}, sprintf('case %d', k));
            end
            % The record may be stored with or without its cell.
            bare = REL; bare.out.ssrho = R;
            testCase.verifyTrue(isequaln(psyrat_gamma_ssrho_summary(bare), S));
        end

        function testTheSpreadDecisionIsCalibratedStrictAndScoped(testCase)
            % The cutoffs of the frozen specification, written out.
            P = psyrat_gamma_ssrho_policy();
            testCase.verifyEqual(P.cutoff.pairs, [24 40]);
            testCase.verifyEqual(P.cutoff.value, [0.1276721312339279 0.10443991622969952]);

            REL = localRel(testCase, 'complete');
            % A spread distribution with all its mass in one bin has its
            % median at the middle of that bin. Bin 4 of 60 on [0, 1.8] is
            % [0.09, 0.12]: median 0.105, between the two cutoffs.
            flag = @(stat, matched, pairs) localFlag(REL, stat, matched, pairs);
            [f, c] = flag(0.105, true, 24);
            testCase.verifyEqual(f, 'not_detected');
            testCase.verifyEqual(c, 0.1276721312339279);
            [f, c] = flag(0.105, true, 40);
            testCase.verifyEqual(f, 'detected', 'The cutoff is the one of the fitted number of pairs.');
            testCase.verifyEqual(c, 0.10443991622969952);
            testCase.verifyEqual(flag(0.135, true, 24), 'detected');
            testCase.verifyEqual(flag(0.075, true, 40), 'not_detected');

            % Strict exceedance: a statistic equal to the cutoff is not a
            % detection, and the next larger number is.
            for k = 1:2
                tie = P.cutoff.value(k);
                testCase.verifyEqual(flag(tie, true, P.cutoff.pairs(k)), 'not_detected', 'A tie is not a detection.');
                testCase.verifyEqual(flag(tie + eps(tie), true, P.cutoff.pairs(k)), 'detected');
                testCase.verifyEqual(flag(tie - eps(tie), true, P.cutoff.pairs(k)), 'not_detected');
            end

            % Outside the evaluated configuration there is no decision,
            % whatever the statistic.
            [f, c] = flag(0.9, false, 24);
            testCase.verifyEqual(f, 'not_calibrated');
            testCase.verifyTrue(isnan(c));
            testCase.verifyEqual(flag(0.9, false, NaN), 'not_calibrated');
            testCase.verifyEqual(flag(0.9, true, 30), 'not_calibrated', 'No cutoff exists for 30 pairs.');

            % The disclosure line says the same thing as the record.
            said = @(stat, matched, pairs) localSpreadLine(REL, stat, matched, pairs);
            testCase.verifySubstring(said(0.135, true, 24), 'between participants is detected.');
            testCase.verifySubstring(said(0.135, true, 24), 'Calibrated cutoff for 24 fitted pairs: 0.1277');
            testCase.verifySubstring(said(0.105, true, 24), 'between participants is not detected.');
            testCase.verifySubstring(said(0.105, true, 40), 'between participants is detected.');
            testCase.verifySubstring(said(0.105, true, 40), 'Calibrated cutoff for 40 fitted pairs: 0.1044');
            testCase.verifySubstring(said(P.cutoff.value(1), true, 24), 'between participants is not detected.');
            testCase.verifySubstring(said(0.9, false, 24), 'No calibrated cutoff applies');
            testCase.verifySubstring(said(0.9, true, 30), 'No calibrated cutoff applies');
            for line = {said(0.9, false, 24), said(0.9, true, 30)}
                testCase.verifyFalse(contains(line{1}, 'detected'), line{1});
                testCase.verifyFalse(contains(line{1}, 'Calibrated cutoff'), line{1});
            end
        end

        function testThePrintedNumbersSupportTheStatedDecision(testCase)
            % The decision compares the statistic with the cutoff at full
            % precision. With four decimals, a statistic just above the
            % 24-pair cutoff and the cutoff both print as 0.1277, beside
            % "above it"; just below, the same two numbers beside "not above
            % it". The line prints the decimals it takes to tell the two
            % apart, so the printed numbers support the decision beside
            % them. A tie prints equal numbers beside "not above it".
            P = psyrat_gamma_ssrho_policy();
            REL = localRel(testCase, 'complete');
            % The decimals at a statistic 1e-5 above each cutoff: four print
            % the two numbers alike (0.1277 and 0.1044), five tell them apart.
            fifth = {{'0.12768', '0.12767'}, {'0.10445', '0.10444'}};
            testCase.assertEqual(P.cutoff.pairs, [24 40]);
            for k = 1:numel(P.cutoff.value)
                c = P.cutoff.value(k);
                n = P.cutoff.pairs(k);
                for stat = [c + 1e-5, c - 1e-5, c + 1e-9, c - 1e-9, c + eps(c), c - eps(c), c]
                    line = localSpreadLine(REL, stat, true, n, '2.36.0');
                    tok = regexp(line, ['posterior median: (\S+)\. Calibrated cutoff for \d+ fitted ' ...
                        'pairs: (\S+)\. The statistic is (above|not above) it'], 'tokens', 'once');
                    testCase.assertNumElements(tok, 3, line);
                    shown = str2double(tok(1:2));
                    if stat > c
                        testCase.verifyEqual(tok{3}, 'above', line);
                        testCase.verifyGreaterThan(shown(1), shown(2), line);
                    else
                        testCase.verifyEqual(tok{3}, 'not above', line);
                        testCase.verifyLessThanOrEqual(shown(1), shown(2), line);
                    end
                    if stat == c
                        testCase.verifyEqual(tok{1}, tok{2}, 'a tie prints equal numbers');
                        testCase.verifyEqual(tok{1}, sprintf('%.4f', c), 'a tie prints four decimals');
                    end
                    if stat == c + 1e-5
                        testCase.verifyEqual(tok(1:2), fifth{k}, line);
                    end
                    % The variance-component window shows the same sentence,
                    % from the summary's spread record, which keeps the
                    % fitted pair count the cutoff is chosen by.
                    S = localSummary(REL, stat, true, n, '2.36.0');
                    testCase.verifyEqual(S.ssrho.spread.pairs, n, line);
                    testCase.verifyEqual(psyrat_gamma_ssrho_lines(S, 'spread'), {line}, line);
                end
                % Away from the cutoff, four decimals as before.
                line = localSpreadLine(REL, c + 0.01, true, n, '2.36.0');
                testCase.verifySubstring(line, sprintf('Calibrated cutoff for %d fitted pairs: %.4f.', n, c));
                testCase.verifySubstring(line, sprintf('posterior median: %.4f.', c + 0.01));
            end
        end

        function testTheDecisionIsMadeOnlyForDrawsOfAnAcceptedVersion(testCase)
            % The cutoffs were calibrated on draws from one CmdStan build
            % (2.36.0). CmdStan 2.38.0 reproduced all 998 calibration fits
            % draw for draw, so its draws get the decision too. A fit whose
            % draws come from any other build, or whose chain files do not
            % record one build, keeps its statistic and gets no decision,
            % and the record and the line name the limit: one completed fit
            % on another build shows that the build runs, not that it
            % reproduces the calibration.
            P = psyrat_gamma_ssrho_policy();
            testCase.verifyEqual(P.cutoff.cmdstan_version, '2.36.0');
            testCase.verifyEqual(P.cutoff.reproduced_cmdstan_versions, {'2.38.0'});
            REL = localRel(testCase, 'complete');
            spread = @(stat, matched, pairs, version) ...
                localSummary(REL, stat, matched, pairs, version).ssrho.spread;
            said = @(stat, matched, pairs, version) localSpreadLine(REL, stat, matched, pairs, version);

            % The calibration build: a decision, and no limit. Its line
            % names no build.
            s = spread(0.9, true, 24, '2.36.0');
            testCase.verifyEqual(s.flag, 'detected');
            testCase.verifyEqual(s.cutoff, P.cutoff.value(1));
            testCase.verifyEqual(s.limits, cell(1, 0));
            testCase.verifyEqual(spread(0.075, true, 40, '2.36.0').flag, 'not_detected');
            testCase.verifyFalse(contains(said(0.9, true, 24, '2.36.0'), 'CmdStan'));

            % The build that reproduced the calibration: the same decision
            % at the same cutoffs, and the line says why the cutoffs apply.
            for k = 1:2
                n = P.cutoff.pairs(k);
                s = spread(0.9, true, n, '2.38.0');
                testCase.verifyEqual(s.flag, 'detected');
                testCase.verifyEqual(s.cutoff, P.cutoff.value(k));
                testCase.verifyEqual(s.pairs, n);
                testCase.verifyEqual(s.limits, cell(1, 0));
                testCase.verifyEqual(s.cmdstan_version, '2.38.0');
                testCase.verifyEqual(s.calibration_cmdstan_version, '2.36.0');
                s = spread(0.05, true, n, '2.38.0');
                testCase.verifyEqual(s.flag, 'not_detected');
                testCase.verifyEqual(s.limits, cell(1, 0));
            end
            line = said(0.9, true, 24, '2.38.0');
            testCase.verifySubstring(line, sprintf('Calibrated cutoff for 24 fitted pairs: %.4f.', P.cutoff.value(1)));
            testCase.verifySubstring(line, ['The statistic is above it: variation of the residual correlation ' ...
                'between participants is detected. The cutoffs were calibrated with draws from CmdStan 2.36.0; ' ...
                'CmdStan 2.38.0, which produced this fit''s draws, reproduced all 998 calibration fits draw ' ...
                'for draw on the cluster the calibration ran on.']);
            testCase.verifySubstring(said(0.05, true, 40, '2.38.0'), ['The statistic is not above it: ' ...
                'variation of the residual correlation between participants is not detected. The cutoffs ' ...
                'were calibrated with draws from CmdStan 2.36.0; CmdStan 2.38.0']);

            % Any other build, newer or older, and a patch release of
            % either accepted build: the statistic only.
            basis = ['the cutoffs were calibrated with draws from CmdStan 2.36.0 and apply also to ' ...
                'CmdStan 2.38.0, which reproduced all 998 calibration fits draw for draw on the cluster the ' ...
                'calibration ran on'];
            for version = {'2.39.0', '2.38.1', '2.37.0', '2.36.1', '2.35.1'}
                v = version{1};
                s = spread(0.9, true, 24, v);
                testCase.verifyEqual(s.flag, 'not_calibrated', v);
                testCase.verifyTrue(isnan(s.cutoff), v);
                testCase.verifyEqual(s.statistic, 0.9, v);
                testCase.verifyEqual(s.limits, {'cmdstan_version'}, v);
                testCase.verifyEqual(s.cmdstan_version, v, v);
                testCase.verifyEqual(s.calibration_cmdstan_version, '2.36.0', v);
                line = said(0.9, true, 24, v);
                testCase.verifySubstring(line, 'posterior median: 0.9000.', v);
                testCase.verifySubstring(line, ['No decision about variation between participants is made: ' ...
                    basis '; this fit''s draws come from CmdStan ' v ', which has not been shown to ' ...
                    'reproduce the calibration.'], v);
                testCase.verifyFalse(contains(line, 'false-positive'), v);
                testCase.verifyFalse(contains(line, 'Calibrated cutoff'), v);
                testCase.verifyFalse(contains(line, 'detected'), v);
                % A statistic below the cutoff gets no decision either: "not
                % detected" is a calibrated decision too.
                s = spread(0.05, true, 24, v);
                testCase.verifyEqual(s.flag, 'not_calibrated', v);
                testCase.verifyEqual(s.limits, {'cmdstan_version'}, v);
                testCase.verifyFalse(contains(said(0.05, true, 24, v), 'detected'), v);
            end

            % No version recorded: the same, with its own limit and words.
            s = spread(0.9, true, 40, '');
            testCase.verifyEqual(s.flag, 'not_calibrated');
            testCase.verifyEqual(s.limits, {'cmdstan_version_unknown'});
            testCase.verifyEqual(s.cmdstan_version, '');
            testCase.verifySubstring(said(0.9, true, 40, ''), ['No decision about variation between ' ...
                'participants is made: ' basis '; the chain files of this fit do not record one CmdStan ' ...
                'version.']);
            s = spread(0.05, true, 40, '');
            testCase.verifyEqual(s.flag, 'not_calibrated');
            testCase.verifyEqual(s.limits, {'cmdstan_version_unknown'});
            % A record without the field is read the same way.
            R = REL.out.ssrho{1};
            R.evaluated = rmfield(R.evaluated, 'cmdstan_version');
            bare = REL;
            bare.out.ssrho = {R};
            s = localSummary(bare, 0.9, true, 40).ssrho.spread;
            testCase.verifyEqual(s.limits, {'cmdstan_version_unknown'});
            testCase.verifyEqual(s.cmdstan_version, '');

            % Both limits: each is named, the configuration first.
            s = spread(0.9, false, 24, '2.39.0');
            testCase.verifyEqual(s.limits, {'configuration', 'cmdstan_version'});
            line = said(0.9, false, 24, '2.39.0');
            testCase.verifySubstring(line, 'No calibrated cutoff applies to this configuration');
            testCase.verifySubstring(line, ['The cutoffs also apply only to draws from CmdStan 2.36.0 or ' ...
                '2.38.0; this fit''s draws come from CmdStan 2.39.0.']);
            % An accepted build is not named as a limit.
            for v = {'2.36.0', '2.38.0'}
                testCase.verifyEqual(spread(0.9, false, 24, v{1}).limits, {'configuration'}, v{1});
                testCase.verifyFalse(contains(said(0.9, false, 24, v{1}), 'CmdStan'), v{1});
            end
            s = spread(0.9, false, 24, '');
            testCase.verifyEqual(s.limits, {'configuration', 'cmdstan_version_unknown'});
            testCase.verifySubstring(said(0.9, false, 24, ''), ['The cutoffs also apply only to draws ' ...
                'from CmdStan 2.36.0 or 2.38.0; the chain files of this fit do not record one CmdStan version.']);
        end

        function testAStatisticThatDoesNotBelongToTheStoredDrawsIsRefused(testCase)
            [REL, R] = localRel(testCase, 'complete');
            R.conditional.statistic = R.conditional.statistic + 1e-6;
            REL.out.ssrho = {R};
            testCase.verifyError(@() psyrat_gamma_ssrho_summary(REL), 'psyrat_gamma_ssrho:summaryInconsistent');
        end

        function testTheLinesOfASummarySayHowItWasScored(testCase)
            [REL, R] = localRel(testCase, 'complete');
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL));
            testCase.verifyEqual(size(lines), [5 1]);
            testCase.verifySubstring(lines{1}, 'Estimand: per-participant table');
            testCase.verifySubstring(lines{1}, 'Gamma analysis 21');
            % The error holds the population person-by-trial variance as
            % well as the participant's own residual variance.
            testCase.verifySubstring(lines{1}, 'Error: the population person-by-trial variance of the contrast plus');
            % The default score length is the one the feasibility study
            % evaluated, and the fitted length is stated beside it.
            testCase.verifySubstring(lines{2}, ['Score length: n = 24 trial pairs for every participant ' ...
                '(the default). Fitted length: 10 complete trial pairs per participant. This is the score ' ...
                'length at which the feasibility study evaluated G and D (24 trial pairs)']);
            testCase.verifySubstring(lines{3}, 'central 95% intervals over 64 retained draws');
            testCase.verifySubstring(lines{3}, 'G for 0 and D for 0 of 12 participants');
            testCase.verifySubstring(lines{4}, 'base integration orders: 0 of 1536');
            testCase.verifySubstring(lines{4}, 'higher-order retry (available): 0');
            testCase.verifySubstring(lines{5}, 'Not reported for this design');

            % A length that was asked for names both ways of asking: a
            % script's 'obs' and the viewer's Trials field.
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL, 'obs', 24, 'CI', .8));
            testCase.verifySubstring(lines{2}, ['n = 24 trial pairs for every participant (chosen in the ' ...
                'viewer''s Trials field or with ''obs'')']);
            testCase.verifySubstring(lines{2}, 'Fitted length: 10 complete trial pairs per participant.');
            testCase.verifySubstring(lines{2}, 'the score length at which the feasibility study evaluated G and D');
            testCase.verifyFalse(contains(lines{2}, 'only'));
            testCase.verifySubstring(lines{3}, 'central 80% intervals');

            % Each participant's own observed length, on request. Another
            % score length is said to be without the study's evidence.
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL, 'obs', 'observed'));
            testCase.verifySubstring(lines{2}, ['Score length: n = 10 trial pairs, each participant''s number ' ...
                'of observed pairs (chosen as observed in the viewer''s Trials field or with ''obs'', ' ...
                '''observed''). Fitted length: 10 complete trial pairs per participant.']);
            testCase.verifySubstring(lines{2}, ['The feasibility study evaluated G and D for a score of 24 ' ...
                'trial pairs only; at another score length they are computed by the same formulas without ' ...
                'that evidence (the default, a blank Trials field or an omitted ''obs'', gives the evaluated ' ...
                'length)']);
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL, 'obs', 12));
            testCase.verifySubstring(lines{2}, ['n = 12 trial pairs for every participant (chosen in the ' ...
                'viewer''s Trials field or with ''obs'')']);
            testCase.verifySubstring(lines{2}, 'evaluated G and D for a score of 24 trial pairs only');

            % Unequal numbers of observed pairs are named as a range.
            R.npairs(1) = 9;
            REL.out.ssrho = {R};
            REL.out.ssinfo{1}.trls1(1) = 9;
            REL.out.ssinfo{1}.trls2(1) = 9;
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL));
            testCase.verifySubstring(lines{2}, ['n = 24 trial pairs for every participant (the default). ' ...
                'Fitted length: 9 to 10 complete trial pairs per participant.']);
            lines = psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL, 'obs', 'observed'));
            testCase.verifySubstring(lines{2}, ['each participant''s own number of observed trial pairs ' ...
                '(9 to 10; chosen as observed in the viewer''s Trials field or with ''obs'', ''observed'')']);
            testCase.verifySubstring(lines{2}, 'evaluated G and D for a score of 24 trial pairs only');

            % A fit whose retry is unused repeats an affected coefficient at
            % the higher integration orders, so the count at the base orders
            % and the final count differ.
            [REL, R] = localRel(testCase, 'complete');
            R.comp.cov(5, 3, 1) = R.comp.cov(5, 3, 1) + 0.5;
            REL.out.ssrho = {R};
            S = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyEqual(S.ssrho.unresolved, struct('G', 0, 'D', 0));
            testCase.verifyEqual([S.ssrho.unusable_first, S.ssrho.unusable_final], [2 0]);
            lines = psyrat_gamma_ssrho_lines(S);
            testCase.verifySubstring(lines{4}, 'base integration orders: 2 of 1536');
            testCase.verifySubstring(lines{4}, 'higher-order retry (available): 0');

            % A fit that used its retry says the scorer's retry is gone, and
            % an unresolved value is counted.
            [REL, R] = localRel(testCase, 'retried');
            R.comp.cov(5, 3, 1) = R.comp.cov(5, 3, 1) + 0.5;
            % A second participant loses D alone (the trial variance enters
            % D and not G), so the two counts differ and cannot be swapped
            % unnoticed.
            R.comp.trial(9, 7) = NaN;
            REL.out.ssrho = {R};
            S = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyEqual(S.ssrho.unresolved, struct('G', 1, 'D', 2));
            testCase.verifyTrue(all(isnan(S.strata.ssrel_table{3, 7:12})));
            testCase.verifyTrue(all(isfinite(S.strata.ssrel_table{7, 7:9})), 'G of participant 7 resolves');
            testCase.verifyTrue(all(isnan(S.strata.ssrel_table{7, 10:12})), 'D of participant 7 does not');
            testCase.verifyTrue(all(all(isfinite(S.strata.ssrel_table{[1 2 4:6 8:12], 7:12}))));
            lines = psyrat_gamma_ssrho_lines(S);
            testCase.verifySubstring(lines{3}, 'G for 1 and D for 2 of 12 participants');
            testCase.verifySubstring(lines{4}, 'base integration orders: 3 of 1536');
            testCase.verifySubstring(lines{4}, 'not available, the fit used its single retry): 3');
        end

        function testTheLinesFollowTheOutputTheyDescribe(testCase)
            % One writer, three outputs: the participant table (default),
            % the component table and the figure.
            REL = localRel(testCase, 'complete');
            S = psyrat_gamma_ssrho_summary(REL, 'obs', 24, 'CI', .9);
            part = psyrat_gamma_ssrho_lines(S);
            testCase.verifyEqual(psyrat_gamma_ssrho_lines(S, 'participants'), part);

            comp = psyrat_gamma_ssrho_lines(S, 'components');
            testCase.verifyEqual(size(comp), [3 1]);
            testCase.verifySubstring(comp{1}, 'Components (Gamma analysis 21)');
            testCase.verifySubstring(comp{1}, 'Fisher-z scale');
            testCase.verifySubstring(comp{1}, 'central 90% interval');
            testCase.verifyEqual(numel(strfind(comp{1}, 'central 90% interval')), 2, ...
                'both rows state the interval width that was asked for');
            % Only the spread median was evaluated; the rest is descriptive.
            testCase.verifySubstring(comp{1}, 'Only that median was evaluated by the feasibility study');
            testCase.verifySubstring(comp{1}, ['that median is the detection statistic, which is compared with ' ...
                'a calibrated cutoff only for a fit in the evaluated configuration whose draws come from ' ...
                'CmdStan 2.36.0']);
            % The rows come from the fitted pairs; a saved table's n_trials
            % column holds the score length.
            testCase.verifySubstring(comp{2}, ['Both rows were estimated from 10 complete trial pairs per ' ...
                'participant and do not depend on the score length']);
            testCase.verifySubstring(comp{2}, 'n_trials column');
            testCase.verifySubstring(comp{3}, 'Not tabulated for this design');
            testCase.verifyFalse(any(contains(comp, 'per-participant table')), ...
                'the component lines do not describe the participant table');

            fig = psyrat_gamma_ssrho_lines(S, 'figure');
            testCase.verifyEqual(size(fig), [2 1]);
            testCase.verifySubstring(fig{1}, 'no reliability curve over the moderator is reported');
            testCase.verifySubstring(fig{2}, ['score length: n = 24 trial pairs for every participant ' ...
                '(chosen in the viewer''s Trials field or with ''obs''); fitted length: 10 complete trial ' ...
                'pairs per participant; the feasibility study evaluated G and D for a score of 24 trial pairs.']);

            % The spread sentence of the fit, for a window that shows the
            % component table: the one the result lines give.
            spread = psyrat_gamma_ssrho_lines(S, 'spread');
            testCase.verifyEqual(size(spread), [1 1]);
            result = psyrat_gamma_ssrho_lines(REL);
            testCase.verifyEqual(spread{1}, result{contains(result, 'Population spread')});

            testCase.verifyEqual(psyrat_gamma_ssrho_lines(S, 'all'), [part; comp]);

            % A run whose stages failed gives the same single line for every
            % output: nothing is reported, and why.
            F = psyrat_gamma_ssrho_summary(localRel(testCase, 'margins_failed'));
            one = psyrat_gamma_ssrho_lines(F);
            testCase.verifyEqual(size(one), [1 1]);
            testCase.verifySubstring(one{1}, 'Estimand: none reported (Gamma analysis 21).');
            for what = {'participants', 'components', 'figure', 'all', 'spread'}
                testCase.verifyEqual(psyrat_gamma_ssrho_lines(F, what{1}), one, what{1});
            end

            % Another word is refused, not read as the default.
            testCase.verifyError(@() psyrat_gamma_ssrho_lines(S, 'surface'), 'psyrat_gamma_ssrho:linesWhat');
            testCase.verifyError(@() psyrat_gamma_ssrho_lines(S, true), 'psyrat_gamma_ssrho:linesWhat');
        end

        function testTheLinesOfAResultSayWhatTheFitDid(testCase)
            [REL, R] = localRel(testCase, 'complete');
            lines = psyrat_gamma_ssrho_lines(REL);
            testCase.verifyEqual(size(lines, 2), 1);
            testCase.verifyEqual(numel(lines), 7);
            testCase.verifySubstring(lines{1}, 'frozen specification gamma21-freeze-v1');
            testCase.verifySubstring(lines{1}, '9d24d9eb591e6f38d576ebfdfe78a4fea0f5b75854205e26c8c51ce61b281440');
            % The hash is named for what it is: the manifest of the frozen
            % sources, not a hash of this toolbox's code.
            testCase.verifySubstring(lines{1}, 'SHA-256 of its source manifest');
            testCase.verifySubstring(lines{2}, ...
                'Stages: margins attempt 1 passed; conditional attempt 1 passed. Single numerical retry: not used.');
            % The settings of the marginal fit the result was computed from.
            testCase.verifySubstring(lines{2}, ['Marginal fit analyzed: attempt 1, seed 4242, 100 warmup and ' ...
                '200 saved iterations per chain, target acceptance 0.90.']);
            testCase.verifyFalse(contains(lines{2}, 'single retry;'));
            testCase.verifySubstring(lines{3}, 'Retained draws: 64');
            testCase.verifySubstring(lines{3}, 'psyrat-gamma21/4242');
            testCase.verifySubstring(lines{4}, 'Cut posterior');
            testCase.verifySubstring(lines{5}, ['Evaluated configuration: not matched (differs in: number of ' ...
                'participants; complete trial pairs; number of chains; warmup iterations; saved iterations; ' ...
                'priors (not default, or not recorded); threading (threaded, or not recorded))']);
            testCase.verifySubstring(lines{5}, ['80 participants with 24 or 40 complete trial pairs each, ' ...
                '4 unthreaded chains, 750 warmup and 500 saved iterations per chain, default priors']);
            testCase.verifySubstring(lines{6}, sprintf('posterior median: %.4f.', R.conditional.statistic));
            testCase.verifySubstring(lines{6}, 'No calibrated cutoff applies');
            testCase.verifySubstring(lines{7}, R.input_sha256);
            % The version is the one written in the chain files of the fit
            % (the stand-in files say 2.36.0).
            testCase.verifySubstring(lines{7}, 'CmdStan version: 2.36.0.');
            % A record without a version (chain files that do not state one,
            % or that disagree) claims none.
            Q = R;
            Q.evaluated.cmdstan_version = '';
            RELq = REL;
            RELq.out.ssrho = {Q};
            unrecorded = psyrat_gamma_ssrho_lines(RELq);
            testCase.verifySubstring(unrecorded{7}, R.input_sha256);
            testCase.verifyFalse(contains(unrecorded{7}, 'CmdStan version'), 'Not recorded, so not claimed.');

            % The retry is named, with the reason the first attempt failed.
            lines = psyrat_gamma_ssrho_lines(localRel(testCase, 'retried'));
            testCase.verifySubstring(lines{2}, ['Stages: margins attempt 1 failed (divergences); margins ' ...
                'attempt 2 passed; conditional attempt 1 passed. Single numerical retry: used.']);
            % The draws then come from the retry, whose seed and iteration
            % counts are not the requested ones; the line says which.
            testCase.verifySubstring(lines{2}, ['Marginal fit analyzed: attempt 2, seed 4243, 200 warmup and ' ...
                '400 saved iterations per chain, target acceptance 0.95 (the single retry; its seed and ' ...
                'iteration counts are not the requested ones).']);

            % A matched configuration, and another recorded CmdStan version:
            % the line prints the record's value.
            R.evaluated.matched = true;
            R.evaluated.pairs = 24;
            R.evaluated.cmdstan_version = '2.35.1';
            REL.out.ssrho = {R};
            lines = psyrat_gamma_ssrho_lines(REL);
            % The label also requires the default priors, so it names them.
            testCase.verifySubstring(lines{5}, ['Evaluated configuration: matched in design size, sampler ' ...
                'settings and priors']);
            testCase.verifySubstring(lines{5}, 'this run has 24 pairs');
            % What the label cannot check is said beside it: the data of
            % the study, its CmdStan build and its score length.
            testCase.verifySubstring(lines{5}, 'simulated Gamma data from one generator');
            testCase.verifySubstring(lines{5}, 'median participant residual correlation 0.4,');
            testCase.verifySubstring(lines{5}, 'fitted with CmdStan 2.36.0');
            testCase.verifySubstring(lines{5}, 'scored G and D for 24 trial pairs');
            testCase.verifySubstring(lines{7}, 'CmdStan version: 2.35.1 (the feasibility study used 2.36.0).');
            % Matched, but the draws come from another build: the statistic
            % is reported and the decision is not made.
            testCase.verifySubstring(lines{6}, sprintf('posterior median: %.4f.', R.conditional.statistic));
            testCase.verifySubstring(lines{6}, ['No decision about variation between participants is made: ' ...
                'the cutoffs were calibrated with draws from CmdStan 2.36.0 and apply also to CmdStan 2.38.0, ' ...
                'which reproduced all 998 calibration fits draw for draw on the cluster the calibration ran ' ...
                'on; this fit''s draws come from CmdStan 2.35.1']);
            testCase.verifyFalse(contains(lines{6}, 'Calibrated cutoff'));

            % Every line is one line of plain ASCII text.
            every = [lines; psyrat_gamma_ssrho_lines(psyrat_gamma_ssrho_summary(REL))];
            for k = 1:numel(every)
                testCase.verifyTrue(ischar(every{k}) && isrow(every{k}));
                testCase.verifyTrue(all(double(every{k}) >= 32 & double(every{k}) < 127), every{k});
            end

            % Anything that is not a Gamma 21 summary or result has no lines.
            for other = {struct('a', 1), [], 'text', struct('out', struct('copula', 1)), ...
                    struct('ssrho', 1), repmat(struct('ssrho', 1, 'strata', 1), 1, 2)}
                testCase.verifyEqual(psyrat_gamma_ssrho_lines(other{1}), cell(0, 1));
            end
        end
    end
end

%==========================================================================
function [REL, R] = localRel(testCase, kind)
% A stand-in Gamma 21 result in the stored layout, around a record computed
% by the real orchestrator on stand-in chains (see the helper class).
% kind: 'complete', 'retried', 'margins_failed' or 'conditional_failed'.
fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
[REL, R] = PsyRATGammaSsrhoFakeFit.result(fx.Folder, kind);
end

function REL = localWithSpread(REL, stat, matched, pairs, version)
% The same result with a spread distribution whose median is stat, and
% with the given evaluated-configuration record (and, when given, the
% CmdStan version of its draws). The spread probabilities
% are placed in at most two neighboring bins so that the median of their
% mixture is stat (to within rounding, which the summary allows for).
R = REL.out.ssrho{1};
nt = size(R.mass, 2);
width = 1.8 / nt;
bin = floor(stat / width) + 1;                 % the bin that holds stat
frac = (stat - (bin - 1) * width) / width;     % position inside it, in [0, 1)
% Mass q below the bin and 1 - q inside it puts the median at fraction
% (0.5 - q) / (1 - q) of the bin.
q = (0.5 - frac) / (1 - frac);
mass = zeros(1, nt);
if q > 0
    mass(bin - 1) = q;
    mass(bin) = 1 - q;
else
    % The median lies in the upper half of the bin: mass above instead.
    q = (frac - 0.5) / frac;
    mass(bin) = 1 - q;
    mass(bin + 1) = q;
end
R.mass = repmat(mass, size(R.mass, 1), 1);
R.conditional.statistic = stat;
R.evaluated.matched = matched;
R.evaluated.pairs = pairs;
if nargin >= 5
    R.evaluated.cmdstan_version = version;
end
REL.out.ssrho = {R};
end

function S = localSummary(REL, stat, matched, pairs, varargin)
S = psyrat_gamma_ssrho_summary(localWithSpread(REL, stat, matched, pairs, varargin{:}));
end

function [flag, cutoff] = localFlag(REL, stat, matched, pairs, varargin)
S = localSummary(REL, stat, matched, pairs, varargin{:});
flag = S.ssrho.spread.flag;
cutoff = S.ssrho.spread.cutoff;
end

function line = localSpreadLine(REL, stat, matched, pairs, varargin)
lines = psyrat_gamma_ssrho_lines(localWithSpread(REL, stat, matched, pairs, varargin{:}));
line = lines{contains(lines, 'Population spread')};
end
