classdef TestGammaDiffTrtLsRecovery < PsyRATTestBase
    % Live CmdStan known-truth recovery for the Gamma / scaled-chi-square static
    % TWO-FACET (test-retest) two-event DIFFERENCE design under the
    % LOCATION-SCALE parameterization (analysis 10, gammascale = 2,
    % NON-concurrent). Increment 6 of the gamma location-scale rollout.
    %
    % GENERATIVE MODEL. Per event e, participant p, occasion o and trial t,
    %   log mu_epot  = b[e] + u_{p,e} + u_{o,e} + u_{t,e}
    %                        + u_{po,e} + u_{pt,e} + u_{ot,e}
    %   log sigma_ep = b_sigma[e] + w_{p,e}
    %   nu_epot      = 2*(mu_epot / sigma_ep)^2,   Y ~ scaled chi-square
    % so Var(Y | e,p) = sigma_ep^2 exactly, with no dependence on the mean or on
    % any facet. (u_{p,1}, u_{p,2}, w_1, w_2) share a person block, matching owner
    % ruling H.
    %
    % WHAT THIS TEST ADDS OVER THE ONE-FACET SIBLING (TestGammaDiffLsRecovery).
    % Analysis 10 is GROUP level and has no subject-level twin, so there are no
    % per-participant assertions here. What replaces them is the two-facet
    % question the increment turns on: under log-nu the residual is an expectation
    % over the five within-person facets and carries exp(2*V); under
    % location-scale sigma_ep has no facet terms and carries none. That asymmetry
    % is why psyrat_gamma_varcomps_trt_ls exists, and the recovery below is the
    % end-to-end check of it.
    %
    % NOTE ON WHAT REL.out.b_sigma IS ON THIS PATH. Unlike the case-8 path, where
    % it is the Stan per-event intercept, the GROUP-level extractor stores the
    % observed-scale residual ENCODING 0.5*log(sigma_res2). Comparisons below are
    % therefore against the CLOSED-FORM observed-scale residual computed from the
    % planted values, not against b_sigma directly. Confusing the two would
    % compare quantities that differ by the whole mean surface.
    %
    % TWO ASSERTIONS THIS TEST DELIBERATELY DOES NOT MAKE, both measured false in
    % increment 4 and easy to reinstate by accident:
    %   - that a log-nu fit gets the coefficient WRONG at an adequate trial count.
    %     It does not; the paired fit below is used for the cross-parameterization
    %     identities, not to show log-nu failing.
    %   - that the two parameterizations' stored residuals agree. They must not:
    %     the log-nu one carries the facet-averaging factor and the location-scale
    %     one does not.
    %
    % CmdStan-gated (skips Incomplete, not Failed, when CmdStan/MatlabStan absent)
    % and R-hat gated (a non-converged fit skips rather than false-passing).

    % Copyright (C) 2016-2026 Peter E. Clayson
    %
    %     This program is free software: you can redistribute it and/or modify
    %     it under the terms of the GNU General Public License as published by
    %     the Free Software Foundation, either version 3 of the License, or
    %     any later version.
    %
    %     This program is distributed in the hope that it will be useful,
    %     but WITHOUT ANY WARRANTY; without even the implied warranty of
    %     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    %     GNU General Public License for more details.
    %
    %     You should have received a copy of the GNU General Public License
    %     along with this program (gpl.txt). If not, see
    %     <http://www.gnu.org/licenses/>.

    methods (TestClassSetup)
        function configureDependencies(testCase)
            PsyRATCmdStanDependencySetup.configure(testCase);
        end
    end

    methods (TestClassTeardown)
        function cleanupCmdStanArtifacts(testCase)
            localCleanupArtifacts(localCmdStanOutputDir(testCase.projectRoot()));
        end
    end

    methods (Test)

        function testLocationScaleTwoFacetDifferenceRecovered(testCase)
            testCase.assumeTrue(logical(exist('gamrnd','file')), ...
                'Statistics Toolbox (gamrnd) required to draw continuous-df scaled chi-square.');

            T = localTruth();
            dataTbl = localSimulateGammaDiffTrtLs(T);

            % ---- Closed-form observed-scale truth -------------------------------
            % Built through the SAME production converters the extractor uses, so
            % this is a recovery check on estimation rather than a second
            % implementation of the algebra (that layer is pinned offline in
            % TestGammaDiffTrtLsConversion).
            [vcT1, vcT2, ccT] = localTruthComponents(T);
            trueG = localDiffG(vcT1, vcT2, ccT, T.ntrl, T.nocc);

            % ---- Fit: analysis 10 under location-scale --------------------------
            rel = localRunDiffTrtGamma(testCase, dataTbl, 'recov_gamma_ls_diff_trt', 2);

            testCase.verifyEqual(rel.analysis, 'trt_diff');
            testCase.verifyEqual(rel.family, 'gamma');
            testCase.verifyEqual(rel.gammascale, 2);
            testCase.verifyEqual(rel.engine, 'cmdstan');

            % ---- Convergence gate: skip, never false-pass ------------------------
            rel = psyrat_assume_converged(testCase, rel, 'gamma ls diff trt');

            % ---- (1) the mean submodel and the person scale SDs ------------------
            bHat   = mean(cell2mat(rel.out.b{1}), 1);        % 1 x 2 per-event log-mean
            ssdHat = mean(rel.out.gamma_disp.s_sd, 1);       % 1 x 2 person log-sigma SD
            rhoHat = mean(rel.out.gamma_disp.rho_ps, 1);     % 1 x 2 provenance only

            fprintf(['[gamma ls diff trt] b hat=[%.3f %.3f] (true [%.3f %.3f])  ' ...
                's_sd hat=[%.3f %.3f] (true [%.2f %.2f])  rho_ps hat=[%.3f %.3f]\n'], ...
                bHat(1), bHat(2), T.b(1), T.b(2), ...
                ssdHat(1), ssdHat(2), T.s_sd(1), T.s_sd(2), rhoHat(1), rhoHat(2));

            for e = 1:2
                testCase.verifyLessThan(abs(bHat(e) - T.b(e)), 0.30, sprintf( ...
                    'Event %d log-mean intercept off: %.3f vs true %.3f.', ...
                    e, bHat(e), T.b(e)));
            end
            testCase.verifyGreaterThan(min(ssdHat), 0.20, sprintf( ...
                'Person log residual-SD SD collapsed: [%.3f %.3f] vs true [%.2f %.2f].', ...
                ssdHat(1), ssdHat(2), T.s_sd(1), T.s_sd(2)));

            % ---- (2) the observed-scale residual, per event -----------------------
            % THE quantity this increment changes. REL.out.b_sigma encodes
            % 0.5*log(sigma_res2), so exp(.)^2 recovers the residual variance and
            % is compared against the closed-form truth on the LOG scale, where the
            % tolerance is interpretable as a proportional error.
            resHat  = exp(mean(cell2mat(rel.out.b_sigma{1}), 1)).^2;   % 1 x 2
            resTrue = [vcT1.sigma_res2, vcT2.sigma_res2];
            fprintf(['[gamma ls diff trt] observed-scale residual hat=[%.3f %.3f] ' ...
                '(true [%.3f %.3f])\n'], resHat(1), resHat(2), resTrue(1), resTrue(2));
            for e = 1:2
                testCase.verifyLessThan(abs(log(resHat(e)/resTrue(e))), 0.45, sprintf( ...
                    ['Event %d observed-scale residual off by %.1f%%: %.3f vs true ' ...
                    '%.3f.'], e, 100*(resHat(e)/resTrue(e) - 1), resHat(e), resTrue(e)));
            end

            % THE RESIDUAL EVENT CONTRAST - asserted separately, because both
            % events could be biased together and still leave the contrast right
            % (or vice versa). This is the estimand the parameterization exists to
            % make readable.
            contrastHat  = 0.5*log(resHat(2)/resHat(1));
            contrastTrue = 0.5*log(resTrue(2)/resTrue(1));
            fprintf('[gamma ls diff trt] residual-SD event contrast hat=%.3f (true %.3f)\n', ...
                contrastHat, contrastTrue);
            testCase.verifyLessThan(abs(contrastHat - contrastTrue), 0.30, sprintf( ...
                ['The residual-SD EVENT CONTRAST is the estimand this design exists ' ...
                'to deliver: recovered %.3f vs true %.3f.'], contrastHat, contrastTrue));

            % ---- (3) the difference-score coefficient ----------------------------
            recG = localDiffGFromRel(rel, T.ntrl, T.nocc);
            fprintf('[gamma ls diff trt] difference-score G hat=%.3f (true %.3f)\n', ...
                recG, trueG);
            testCase.verifyGreaterThan(recG, 0, 'Difference-score G must be positive.');
            testCase.verifyLessThan(recG, 1, 'Difference-score G must be below 1.');
            testCase.verifyLessThan(abs(recG - trueG), 0.12, sprintf( ...
                'Difference-score generalizability off: %.3f vs true %.3f.', recG, trueG));

            % The design point must actually sit below the near-ceiling regime, or
            % the coefficient surface is being tested weakly - the criticism
            % increment 4's ledger records against its own design point.
            testCase.verifyLessThan(trueG, 0.90, sprintf( ...
                ['This recovery is meant to sit well below G ~ 0.98; true G is ' ...
                '%.3f. If the design drifted upward the coefficient surface is ' ...
                'being tested weakly again.'], trueG));
        end

        function testCrossParameterizationIdentitiesHold(testCase)
            % The validation gate the rollout doc sets for every increment: fit the
            % SAME simulated data under both parameterizations and check what must
            % agree and what must not. Checks (a), (c) and (d) compare the two fits.
            % Check (b) compares each fit with its known answer.
            testCase.assumeTrue(logical(exist('gamrnd','file')), ...
                'Statistics Toolbox (gamrnd) required.');

            T = localTruth();
            dataTbl = localSimulateGammaDiffTrtLs(T);

            % The answer that check (b) compares with belongs to these scores and to no others.
            [reference, coefficient, averageScore] = localReference();
            testCase.assertEqual([mean(dataTbl.meas(strcmp(dataTbl.event,'E1'))) ...
                mean(dataTbl.meas(strcmp(dataTbl.event,'E2')))], averageScore, 'RelTol', 1e-9, ...
                ['The simulated scores are not those of the reference values. See the ' ...
                'comment of check (b).']);

            relLs = localRunDiffTrtGamma(testCase, dataTbl, 'recov_gamma_ls_diff_trt_pairA', 2);
            relNu = localRunDiffTrtGamma(testCase, dataTbl, 'recov_gamma_lognu_diff_trt_pairB', 1);

            relLs = psyrat_assume_converged(testCase, relLs, 'ls diff trt identity (ls)');
            relNu = psyrat_assume_converged(testCase, relNu, 'ls diff trt identity (lognu)');

            % (a) THE MEAN SUBMODEL IS THE SAME in the two programs, so the two fits
            % must agree on it. The builders write it byte for byte alike (compare the
            % two files in tests/fixtures/gamma_trt); the goldens differ in the constants
            % of their cell coordinates as well. Here the claim is confirmed on live fits.
            bLs = mean(cell2mat(relLs.out.b{1}), 1);
            bNu = mean(cell2mat(relNu.out.b{1}), 1);
            fprintf('[gamma ls diff trt identity] b (ls)=[%.3f %.3f] b (lognu)=[%.3f %.3f]\n', ...
                bLs(1), bLs(2), bNu(1), bNu(2));
            for e = 1:2
                testCase.verifyLessThan(abs(bLs(e) - bNu(e)), 0.15, sprintf( ...
                    ['Event %d log-mean intercept differs across parameterizations ' ...
                    '(%.3f vs %.3f); the mean submodel is the same, so these ' ...
                    'must agree.'], e, bLs(e), bNu(e)));
            end

            % (b) THE VARIANCE COMPONENTS ON THE SCALE OF THE SCORES must reach the known
            % answer. The simulated scores never change, so the right posterior medians are
            % known: tests/fixtures/gamma_trt/reference_medians.py computes them for both
            % noise forms, with the priors of PsyRAT but without PsyRAT and without Stan.
            % Every median of each fit must lie within a factor of 1.20 of its reference.
            %
            % G and D of the difference score, across trials and occasions, must lie within .01
            % and .02. They contain the covariances between the events and the residual as well.
            %
            % WHY MEDIANS. The posterior average of these components is infinite: each one
            % contains exp(occasion variance), and the occasion SD has a half-t prior. PsyRAT
            % withholds the averages of the SDs and SEMs formed from them for the same reason.
            % An average of 1,500 draws can hang on one draw. G and D lie between 0 and 1.
            %
            % WHY NOT ONE FIT AGAINST THE OTHER, as this check did until December 2026. The two
            % forms are different models of the noise. On 2,016 other simulated data sets two
            % correct programs missed the old limits in 44% with averages and in 33% with
            % medians. Of 41 errors planted in both fits the old check noticed 4.
            %
            % WHAT THIS CHECK DOES NOT SEE: small shifts. The old fixed prior center, for
            % example, moves these medians by only a few percent. Covariances of the trial
            % effects set to zero can pass too; TestGammaDiffTrtExtractorCrossCovs pins them.
            %
            % WHEN A PRIOR OF ANALYSIS 10 OR THE SIMULATION CHANGES ON PURPOSE, make the same
            % change in the script, which holds its own copy of the priors and of the design.
            % Then run it and replace the numbers. The limits stay. Do not wait for this check to
            % fail: after a moderate change of a prior it can pass with the old numbers.
            %
            % The medians describe these scores, not the planted values. With four occasions
            % the occasion component is uncertain. Here its medians are 1.5 to 2.5 times the
            % value realized in the four simulated occasions.
            slots = {'id_varcov','trl_varcov','tid_varcov','oid_varcov','occ_varcov','to_varcov'};
            fits  = {relLs, relNu}; formName = {'location-scale','log-nu'};
            for f = 1:2
                for k = 1:numel(slots)
                    draws = cell2mat(fits{f}.out.(slots{k}){1});
                    draws = [draws(:,1,1) draws(:,2,2)];
                    testCase.verifyTrue(all(isfinite(draws(:)) & draws(:) >= 0), sprintf( ...
                        '%s fit, %s: a draw is negative or not finite.', formName{f}, slots{k}));
                    v = median(draws, 1); r = reference(k,:,f);
                    fprintf(['[gamma ls diff trt identity] %s, %s: medians [%.4g %.4g], ' ...
                        'reference [%.4g %.4g]\n'], formName{f}, slots{k}, v, r);
                    for e = 1:2
                        testCase.verifyLessThan(abs(log(v(e)/r(e))), log(1.20), sprintf( ...
                            ['%s fit, %s event %d: the median %.4g is more than a factor of ' ...
                            '1.20 away from the reference %.4g. See the comment of check (b).'], ...
                            formName{f}, slots{k}, e, ...
                            v(e), r(e)));
                    end
                end
                v = [localDiffGFromRel(fits{f}, T.ntrl, T.nocc, 'gen'), ...
                     localDiffGFromRel(fits{f}, T.ntrl, T.nocc, 'dep')]; r = coefficient(f,:);
                fprintf(['[gamma ls diff trt identity] %s, difference score: G and D ' ...
                    '[%.3f %.3f], reference [%.3f %.3f]\n'], formName{f}, v, r);
                testCase.verifyTrue(all(abs(v - r) < [0.01 0.02]), sprintf( ...
                    ['%s fit: G and D of the difference score are %.3f and %.3f; the ' ...
                    'references are %.3f and %.3f, the limits .01 and .02. See the comment ' ...
                    'of check (b).'], formName{f}, v, r));
            end

            % (c) THE RESIDUALS MUST NOT AGREE, and the direction is predictable.
            % The log-nu observed-scale residual carries the facet-averaging factor
            % exp(2*V) that the location-scale one has no counterpart for, so the
            % log-nu residual must be the LARGER. Direction is asserted; the
            % magnitude is printed as a diagnostic, because a sharp prediction
            % would require reconstructing e_cond_var from parameters neither path
            % stores, and because sigma_res2 is recovered by subtraction so the
            % ratio is not cleanly exp(2*V).
            %
            % THE ASSERTION BELOW WAS MISSING until 2026-08-04: the comment claimed
            % a direction check that the code did not make, so this block printed
            % and asserted nothing. Found by reading the emitted diagnostics against
            % the comment during the first live run. Measured on that run:
            % ratio = [1.562, 1.481]. The size to expect on these data is about
            % exp(4*V) = 1.464, with V the log variance of the cell means within a person
            % (.095): once from the converter, once because the log-nu fit puts the average
            % residual of cells with different means too high.
            resLs = exp(mean(cell2mat(relLs.out.b_sigma{1}), 1)).^2;
            resNu = exp(mean(cell2mat(relNu.out.b_sigma{1}), 1)).^2;
            fprintf(['[gamma ls diff trt identity] observed-scale residual: ' ...
                'ls=[%.3f %.3f] lognu=[%.3f %.3f] ratio=[%.3f %.3f]\n'], ...
                resLs(1), resLs(2), resNu(1), resNu(2), ...
                resNu(1)/resLs(1), resNu(2)/resLs(2));
            for e = 1:2
                testCase.verifyGreaterThan(resNu(e), resLs(e), sprintf( ...
                    ['Event %d: the log-nu observed-scale residual (%.3f) must ' ...
                    'exceed the location-scale one (%.3f) - it carries the ' ...
                    'exp(2*V) facet-averaging factor that the location-scale ' ...
                    'residual has no counterpart for.'], e, resNu(e), resLs(e)));
            end

            % (d) THE STRUCTURAL CONTRAST that reproduced on both previous
            % increments (2.9x on the one-facet subject-level design, ~2.4x on the
            % one-facet difference): log-nu needs a LARGER person-dispersion SD,
            % because its single parameter must describe amplitude and precision
            % together. Direction only - the multiplier is design-dependent and
            % asserting a value would be overfitting one configuration.
            ssdLs = mean(relLs.out.gamma_disp.s_sd, 1);
            svNu  = mean(relNu.out.gamma_disp.s_v, 1);
            fprintf(['[gamma ls diff trt identity] s_sd (ls)=[%.3f %.3f]  ' ...
                's_v (lognu)=[%.3f %.3f]\n'], ssdLs(1), ssdLs(2), svNu(1), svNu(2));
            testCase.verifyGreaterThan(mean(svNu), mean(ssdLs), sprintf( ...
                ['The log-nu person-dispersion SD (mean %.3f) should exceed the ' ...
                'location-scale one (mean %.3f): it must describe amplitude and ' ...
                'precision with one parameter.'], mean(svNu), mean(ssdLs)));
        end

    end
end

% -------------------------------------------------------------------------

function T = localTruth()
%Known truth for the location-scale two-facet difference recovery. Collected in
%one place so both tests plant identical values.
T = struct();
T.b       = [log(5.5), log(4.0)];   % per-event log-mean: event 2 LOWER amplitude
T.b_sigma = [0.606136, 1.006136];   % per-event log residual SD: event 2 HIGHER
%ASYMMETRY IS THE POINT, exactly as in the one-facet sibling: event 2 has the
%lower amplitude and the higher residual SD, so both terms push the implied
%log-nu contrast the same way and the amplitude/precision blend is maximal.
T.s_p     = [0.22, 0.22];           % person
T.s_o     = [0.12, 0.12];           % occasion
T.s_t     = [0.15, 0.15];           % trial
T.s_po    = [0.18, 0.18];           % person x occasion
T.s_pt    = [0.14, 0.14];           % person x trial
T.s_ot    = [0.08, 0.08];           % occasion x trial
T.s_sd    = [0.50, 0.50];           % person log-sigma SD
T.rho_mean = 0.60;                  % cross-event person MEAN correlation
T.rho_fac  = 0.50;                  % cross-event correlation, other five factors
T.rho_ps   = -0.30;                 % person mean <-> log-sigma corr, event 1 (event 2: -0.24)
T.nsub = 70;
T.nocc = 4;
T.ntrl = 15;                        % per occasion per event
%DESIGN POINT. nocc = 4 rather than 2: increment 4's case-25 ledger records that
%at low occasion counts the whole observed scale is estimated high, and with only
%two occasions the occasion main effect and its two interactions compete for the
%same variance. ntrl = 15 keeps the table at 70*4*15*2 = 8400 rows, comparable to
%increment 5's 6400, and puts the difference-score coefficient below the
%near-ceiling regime rather than at G ~ 0.98.
end

function [vc1, vc2, cc] = localTruthComponents(T)
%Closed-form observed-scale components and cross-cell covariances at the planted
%truth, through the production converters.
vc1 = psyrat_gamma_varcomps_trt_ls(T.b(1), T.s_p(1), T.s_o(1), T.s_t(1), ...
    T.s_po(1), T.s_pt(1), T.s_ot(1), T.b_sigma(1), T.s_sd(1));
vc2 = psyrat_gamma_varcomps_trt_ls(T.b(2), T.s_p(2), T.s_o(2), T.s_t(2), ...
    T.s_po(2), T.s_pt(2), T.s_ot(2), T.b_sigma(2), T.s_sd(2));
cc = psyrat_gamma_crosscov_trt(T.b(1), T.s_p(1), T.s_o(1), T.s_t(1), ...
    T.s_po(1), T.s_pt(1), T.s_ot(1), ...
    T.b(2), T.s_p(2), T.s_o(2), T.s_t(2), T.s_po(2), T.s_pt(2), T.s_ot(2), ...
    T.rho_mean, T.rho_fac, T.rho_fac, T.rho_fac, T.rho_fac, T.rho_fac);
end

function g = localDiffG(vc1, vc2, cc, ntrl, nocc)
%True difference-score generalizability, computed by driving the PRODUCTION
%kernel (psyrat_diffrel_trt) with the closed-form components as a single draw.
%Using the real kernel rather than a hand formula keeps the truth and the
%recovered value on the same definition, including the non-concurrent policy
%(owner ruling 2026-11-09, ledger S14: all six crossed cross-covs as estimated,
%residual covariance 0). This simulation correlates the trial-indexed effects
%across events (rho_fac), so the person x trial cross-cov moves this truth.
bp  = localVarcov(vc1.sigma_p2,  vc2.sigma_p2,  cc.cov_p);
bo  = localVarcov(vc1.sigma_o2,  vc2.sigma_o2,  cc.cov_o);
bpo = localVarcov(vc1.sigma_po2, vc2.sigma_po2, cc.cov_po);
bt  = localVarcov(vc1.sigma_t2,  vc2.sigma_t2,  cc.cov_t);
bpi = localVarcov(vc1.sigma_pt2, vc2.sigma_pt2, cc.cov_pt);
boi = localVarcov(vc1.sigma_ot2, vc2.sigma_ot2, cc.cov_ot);
er_var = [0.5*log(vc1.sigma_res2), 0.5*log(vc2.sigma_res2)];

out = psyrat_diffrel_trt('bp',bp,'bpi',bpi,'bpo',bpo,'bt',bt,'bo',bo, ...
    'boi',boi,'er_var',er_var,'obs',[ntrl ntrl],'nocc',[nocc nocc], ...
    'reltype',3,'est','gen','CI',0.95,'er_cov',0);
g = out.pt;
end

function g = localDiffGFromRel(rel, ntrl, nocc, est)
%Recovered difference-score generalizability (est 'gen', the default) or dependability
%('dep') across trials and occasions, from the stored posterior draws
%through the same kernel. Slot -> argument mapping is the relsummary wiring:
%id->bp, tid->bpi, oid->bpo, trl->bt, occ->bo, to->boi.
if nargin < 4, est = 'gen'; end
out = psyrat_diffrel_trt( ...
    'bp',  cell2mat(rel.out.id_varcov{1}), ...
    'bpi', cell2mat(rel.out.tid_varcov{1}), ...
    'bpo', cell2mat(rel.out.oid_varcov{1}), ...
    'bt',  cell2mat(rel.out.trl_varcov{1}), ...
    'bo',  cell2mat(rel.out.occ_varcov{1}), ...
    'boi', cell2mat(rel.out.to_varcov{1}), ...
    'er_var', cell2mat(rel.out.b_sigma{1}), ...
    'obs',[ntrl ntrl],'nocc',[nocc nocc], ...
    'reltype',3,'est',est,'CI',0.95,'er_cov',0);
g = out.pt;
end

function [m, coefficient, averageScore] = localReference()
%Printed by tests/fixtures/gamma_trt/reference_medians.py for the scores of localSimulateGammaDiffTrtLs.
%m: median; component x event x noise form (location-scale, log-nu). Components: person, trial,
%person x trial, person x occasion, occasion, trial x occasion.
%coefficient: averages of G and D of the difference score; noise form x (G, D).
averageScore = [6.3193667180 4.2863609848];
m = cat(3, [ ...
    2.592 0.837; ...
    0.831 0.395; ...
    1.027 0.510; ...
    1.526 0.670; ...
    1.717 0.384; ...
    0.234 0.098], [ ...
    2.519 0.739; ...
    0.853 0.357; ...
    1.063 0.507; ...
    1.582 0.744; ...
    1.878 0.430; ...
    0.235 0.067]);
coefficient = [0.667 0.552; 0.626 0.521];
end

function m = localVarcov(v1, v2, cv)
%[1 x 2 x 2] cross-condition (co)variance for a single "draw" of truth.
m = zeros(1,2,2);
m(1,1,1) = v1;
m(1,2,2) = v2;
m(1,1,2) = cv;
m(1,2,1) = cv;
end

function tbl = localSimulateGammaDiffTrtLs(T)
% Two-event Persons x Occasions x Trials long table from the LOCATION-SCALE
% generative model. Y = gamrnd(nu/2, 2*mu/nu) has E[Y] = mu and
% Var[Y] = 2*mu^2/nu; with nu = 2*(mu/sigma)^2 that is Var[Y] = sigma^2,
% independent of mu AND of every facet. nu is computed per OBSERVATION (it moves
% with the crossed mean effects) while sigma is per participant per event - the
% asymmetry that makes this a different model from the log-nu form rather than a
% reparameterization of it.
rng(12345);

% Person block: two mean effects correlated rho_mean across events, and two scale
% effects: event 1 correlated rho_ps with its own mean effect, event 2 rho_ps times
% sqrt(1-rho_mean^2), because only the part of its mean effect not shared with event 1 enters.
z = randn(T.nsub, 4);
u_p = zeros(T.nsub,2);
u_p(:,1) = T.s_p(1) * z(:,1);
u_p(:,2) = T.s_p(2) * (T.rho_mean*z(:,1) + sqrt(1-T.rho_mean^2)*z(:,2));
w_p = zeros(T.nsub,2);
w_p(:,1) = T.s_sd(1) * (T.rho_ps*z(:,1) + sqrt(1-T.rho_ps^2)*z(:,3));
w_p(:,2) = T.s_sd(2) * (T.rho_ps*z(:,2) + sqrt(1-T.rho_ps^2)*z(:,4));

% The five remaining crossed factors, each a cross-event pair correlated rho_fac.
u_o  = localCrossEventEffects(T.nocc,               T.s_o,  T.rho_fac);
u_t  = localCrossEventEffects(T.ntrl,               T.s_t,  T.rho_fac);
u_po = localCrossEventEffects(T.nsub*T.nocc,        T.s_po, T.rho_fac);
u_pt = localCrossEventEffects(T.nsub*T.ntrl,        T.s_pt, T.rho_fac);
u_ot = localCrossEventEffects(T.nocc*T.ntrl,        T.s_ot, T.rho_fac);

nrow = T.nsub * T.nocc * T.ntrl * 2;
ids  = cell(nrow,1);
evt  = cell(nrow,1);
tme  = cell(nrow,1);
meas = zeros(nrow,1);
r = 0;
for p = 1:T.nsub
    for e = 1:2
        sigma_ep = exp(T.b_sigma(e) + w_p(p,e));
        for o = 1:T.nocc
            ipo = (p-1)*T.nocc + o;
            for t = 1:T.ntrl
                ipt = (p-1)*T.ntrl + t;
                iot = (o-1)*T.ntrl + t;
                r = r + 1;
                ids{r} = sprintf('S%03d', p);
                evt{r} = sprintf('E%d', e);
                tme{r} = sprintf('T%d', o);
                logmu = T.b(e) + u_p(p,e) + u_o(o,e) + u_t(t,e) ...
                    + u_po(ipo,e) + u_pt(ipt,e) + u_ot(iot,e);
                mu = exp(logmu);
                nu = 2 * (mu / sigma_ep)^2;
                meas(r) = gamrnd(nu/2, 2*mu/nu);
            end
        end
    end
end
tbl = table(ids, meas, evt, tme, 'VariableNames', {'id','meas','event','time'});
end

function u = localCrossEventEffects(n, sd, rho)
%n levels x 2 events of a zero-mean normal effect, correlated rho across events.
z = randn(n, 2);
u = zeros(n, 2);
u(:,1) = sd(1) * z(:,1);
u(:,2) = sd(2) * (rho*z(:,1) + sqrt(1-rho^2)*z(:,2));
end

function rel = localRunDiffTrtGamma(testCase, dataTbl, tag, gammascale)
% Group-level (case 10) non-concurrent two-facet gamma difference fit.
% gammascale selects the parameterization; everything else is held identical so
% the paired fits differ in exactly one thing.
baseDir = localCmdStanOutputDir(testCase.projectRoot());
outDir = fullfile(baseDir, tag);
if ~exist(outDir, 'dir'), mkdir(outDir); end
args = { ...
    'data', dataTbl, ...
    'family', 'gamma', ...
    'diffest', 2, ...
    'chains', 2, ...
    'warmup', 750, ...
    'sampling', 750, ...
    'seed', 12345, ...
    'verbose', 0, ...
    'showgui', 1, ...
    'cmdstanoutdir', outDir};
%Always pass gammascale explicitly. Until 2026-08-07 omitting it meant log-nu,
%so only the ==2 case needed an argument; ruling 33 flipped the default to
%location-scale for the movable analyses, and an omitted gammascale now
%resolves to 2 - the log-nu arm of a paired fit must say gammascale=1 or it
%silently refits location-scale.
args = [args, {'gammascale', gammascale}];
rel = psyrat_computevarcomp(args{:});
end

function outdir = localCmdStanOutputDir(projectRoot)
outdir = fullfile(projectRoot, 'tests', 'integration', 'cmdstan_artifacts');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
end

function localCleanupArtifacts(baseDir)
for p = {fullfile(baseDir, 'recov_gamma_ls_diff_trt'), ...
         fullfile(baseDir, 'recov_gamma_ls_diff_trt_pairA'), ...
         fullfile(baseDir, 'recov_gamma_lognu_diff_trt_pairB')}
    if isfolder(p{1})
        try
            rmdir(p{1}, 's');
        catch
            warning('tests:cleanupDirFailed', ...
                'Could not remove recovery artifact directory ''%s''.', p{1});
        end
    end
end
pats = {'cmdstan*.stan', 'cmdstan*.hpp', 'cmdstan18-*', 'output-*.csv', 'temp.data.R'};
for i = 1:numel(pats)
    files = dir(fullfile(baseDir, pats{i}));
    for j = 1:numel(files)
        if ~files(j).isdir
            delete(fullfile(baseDir, files(j).name));
        end
    end
end
dirs = dir(fullfile(baseDir, 'cmdstan_*'));
dirs = dirs([dirs.isdir]);
dirs = dirs(~ismember({dirs.name}, {'.', '..'}));
for i = 1:numel(dirs)
    try
        rmdir(fullfile(baseDir, dirs(i).name), 's');
    catch
        % best-effort cleanup
    end
end
end
