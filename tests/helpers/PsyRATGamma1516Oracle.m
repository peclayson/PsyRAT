classdef PsyRATGamma1516Oracle
    % PsyRATGamma1516Oracle  Independent oracle for the reported quantities of the
    % Gamma location-scale dynamic two-facet difference analyses (15 and 16).
    %
    % SCOPE: WHAT AGREEMENT WITH THIS ORACLE ESTABLISHES, AND WHAT IT CANNOT
    %   Establishes (checks A2 and A3 of the R4 specification):
    %     - that the production calculators implement the derivation document
    %       documentation/gamma_dynamic_twofacet_derivation.md, sections 1 to
    %       5, as a second implementation by another algebraic route does;
    %     - that the allocation of components to universe score, relative
    %       error, and absolute error, and the projection to a D-study,
    %       follow from the stated probability model and the stated
    %       measurement procedure (enumeration of cell pairs in the reference
    %       generator; simulation in PsyRATGamma1516Definitions).
    %   Cannot establish: that the definitional choices below are the right
    %   ones. They are ONE reading, shared through the derivation document by
    %   this oracle, the definitions class, the reference generator, the
    %   existing test helper, and production. An error in one of them passes
    %   every check in this package. Each is listed with the independent
    %   evidence it would need.
    %      1. Kinds and facets: CE (consistency) fixes occasions, CS
    %         (stability) fixes trials, CES (combined) fixes neither.
    %         Evidence: a source-blind derivation from Rocha et al. (2026),
    %         Table 3 and text.
    %      2. The target is the observed-scale variance of the conditional
    %         mean surface plus E[sigma^2], not the decomposition of Y given
    %         every realized effect. Evidence: owner ruling; an end-to-end
    %         simulation that estimates the coefficient from simulated raw
    %         scores (retest or split correlation), not from parameters.
    %      3. Residual slot E = R + Q with Q counted once; the cross-event
    %         residual covariance is C_POT only (independent observation
    %         errors). Evidence: source-blind derivation; a data check of
    %         the independence of observation errors across events.
    %      4. The three observation-variance targets: population mean of the
    %         person variances, the typical person, and a participant's own
    %         variance with population mean components and location effects
    %         not conditioned on the scale effect. Evidence: owner ruling; a
    %         variant conditional on all effects needs its own derivation.
    %      5. The same ordinal trial index shares the T, PT, and OT effects
    %         across events; event e uses the first n_e levels; the overlap
    %         is min(n_1, n_2). Rocha et al. (2026), Table 6, divides
    %         covariance terms by the harmonic mean of the counts instead;
    %         the two agree only for equal counts. Evidence: owner ruling on
    %         the measurement situation (a code-versus-paper item); a data
    %         check that trial-position effects are shared across events.
    %      6. Trial and person-by-trial effects are shared across occasions
    %         (not nested in occasion), so their components divide by n and
    %         not by n*n_o. Evidence: as 5; Table 3 agrees.
    %      7. Fractional counts enter the formulas as they are (effective-
    %         count projection); a participant's count is the median over
    %         the occasions attended, not rounded; the group count is the
    %         median per occupied cell, rounded half away from zero (R4).
    %         A stored count below 1 is outside the domain of that rule and
    %         is refused, here and in production (resolved 2026-11-19 by
    %         reading the interface's validation; no ruling needed).
    %         Evidence: owner ruling (on file); a check against the
    %         variance of an irregular observed mean, which does not exist.
    %      8. Both events have the same n_o, and a participant's D-study n_o
    %         is the supplied projection, not the number attended. Evidence:
    %         owner ruling.
    %      9. The single-observation ICC sets n_1 = n_2 = n_o = 1 for every
    %         kind (the CE universe keeps the person-by-occasion term).
    %         Evidence: Table 3 (unscaled components).
    %     10. Coefficients are functions of population parameters; the fit's
    %         zero-sum coordinates are computational. Evidence: estimation
    %         recovery and calibration (R4 stage S), not this package.
    %     11. The two-moderator product term is the uncentered product z1*z2
    %         of the supplied values. Evidence: owner ruling; the density
    %         identity (A1) for the emitted design column.
    %     12. Quantities are evaluated per posterior draw and then
    %         summarized (mean; equal-tailed quantiles). Evidence: the A2
    %         comparison with distinct draws in tests/TestGamma1516Oracle.m.
    %
    % PURPOSE
    %   For ONE set of parameter values, one D-study design, and one moderator
    %   profile, this class returns every quantity that analyses 15 and 16
    %   report (R4 specification, section 5): the seven observed-scale mean
    %   variance components of each event, their cross-event covariances, the
    %   components of the event contrast (the difference score), the
    %   observation variances, the allocation of components to universe score,
    %   relative error, and absolute error for the three coefficient kinds, and
    %   from those the generalizability coefficient G (relative error), the
    %   dependability coefficient D (absolute error), the single-observation
    %   intraclass correlations, and the relative and absolute standard errors
    %   of measurement, for the group and for one participant.
    %
    %   "Reliability" is only the umbrella term here. G and D are not
    %   interchangeable: G uses relative error, D uses absolute error.
    %
    % INDEPENDENCE (the reason this file exists)
    %   The oracle is compared with the toolbox's production calculators
    %   (check A2 of the R4 specification). Agreement is evidence only if the
    %   two were written separately. This file was therefore written from the
    %   mathematical specification, without opening the production
    %   calculators, and it calls no toolbox function.
    %
    %   Files that WERE consulted while writing this file:
    %     documentation/gamma_dynamic_twofacet_derivation.md (sections 1 to 5,
    %         and the section on stable evaluation, which describes the route
    %         production takes)
    %     documentation/gamma_dynamic_twofacet_validation.md
    %     tests/fixtures/gamma_difftrt/cell_program.stan
    %         (then the golden program: parameter names and the
    %         parameterization of the Gamma density)
    %     SCIENTIFIC_FORMULA_AUDIT.md, SCIENTIFIC_FORMULA_TRACEABILITY_TABLE.md
    %         (Rocha et al., 2026, Tables 3 and 6 as stated there)
    %     the R4 specification (R4_SPEC_CONSOLIDATED.md, sections 1, 4, 5) and
    %         its base text (R4_PROMOTION_CRITERIA_DRAFT7.md)
    %     tests/helpers/PsyRATGammaDynamicTwoFacetRecovery.m (test-side code;
    %         read for the argument layout of its components and coefficients
    %         methods, which the tests use as a third point of comparison)
    %     the statistical review of this unit (UNIT12O_REVIEW_STATS.md), read
    %         for the revision of 2026-11-19. It describes in words what the
    %         reviewer read in production (for example that production
    %         stabilizes contrasts with square roots, and that the stored
    %         group count is floored at 1 after rounding; that floor turned
    %         out to be unreachable below 1, see defaultGroupCounts). No formula in
    %         this file was changed toward or away from those descriptions;
    %         the paired contrast route below was derived here.
    %
    %   Files that were NOT opened, searched, or copied from:
    %     subroutines/calculation/psyrat_gamma_difftrt_contrast.m
    %     subroutines/calculation/psyrat_gamma_difftrt_metrics.m
    %     subroutines/calculation/psyrat_rel_diffdynrel_trt_gamma_ls.m
    %     subroutines/calculation/psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m
    %     subroutines/calculation/psyrat_ssrel_diffdynrel_trt_gamma_ls.m
    %     subroutines/calculation/psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls.m
    %     subroutines/calculation/psyrat_gamma_mean_remainder_trt.m
    %     subroutines/calculation/psyrat_gamma_varcomps_trt_ls_stable.m
    %     subroutines/calculation/psyrat_gamma_crosscov_trt_stable.m
    %     every other psyrat_gamma_* file under subroutines/calculation/
    %     subroutines/calculation/psyrat_dynrel_summary.m
    %     subroutines/estimation/psyrat_computevarcomp.m
    %
    %   tests/TestGamma1516Oracle.m enforces the absence of calls by a text
    %   scan of this file with comments removed. That scan relies on one
    %   convention: no string literal in this file contains a percent sign.
    %
    % MODEL (specification section 1; Stan names in brackets)
    %   For event e, person p, occasion o, trial t, at moderator values z:
    %     log mu_epot = alpha_e(z) + U_P + U_O + U_T + U_PO + U_PT + U_OT
    %     log sigma_ep = ell_e(z) + W_ep
    %     Y_epot | mu, sigma ~ Gamma(shape = (mu/sigma)^2, rate = mu/sigma^2)
    %   so that E[Y | mu, sigma] = mu and Var(Y | mu, sigma) = sigma^2.
    %   alpha_e(z) = b(e) + sum over terms of b_dim * term          [b, b_dim]
    %   ell_e(z)   = b_sigma(e) + sum over terms of b_sigma_dim * term
    %                                                    [b_sigma, b_sigma_dim]
    %   The terms are z1 for one moderator, and z1, z2, z1*z2 for two. The
    %   slope vectors are interleaved by event, as the Stan program emits
    %   them: [event 1 term 1, event 2 term 1, event 1 term 2, ...].
    %   Each block is centered bivariate normal across events and independent
    %   of the other blocks:
    %     P  person              SDs sd_id(1:2),  correlation cor_id(1,2)
    %     O  occasion            SDs sd_occ,      correlation cor_o
    %     T  trial               SDs sd_trl,      correlation cor_t
    %     PO person by occasion  SDs sd_oid,      correlation cor_po
    %     PT person by trial     SDs sd_tid,      correlation cor_pt
    %     OT occasion by trial   SDs sd_to,       correlation cor_ot
    %   W has SDs sd_id(3:4). Its correlations with the person location
    %   effects, cor_id(1:2,3:4), and its cross-event correlation cor_id(3,4)
    %   enter no reported quantity (section 4: a centered observation error is
    %   uncorrelated with the conditional mean).
    %
    % ALGEBRAIC ROUTE FOR THE SEVEN MEAN COMPONENTS
    %   Specification section 2 gives two expressions for the component
    %   supported on a set S of the facets {P, O, T}: an alternating sum of the
    %   pair covariance F(B) over the subsets B of S, and a sum of products of
    %   expm1 terms over the nonempty subsets of the six blocks whose supports
    %   have union S. The section on stable evaluation says that production
    %   sums by support union. This oracle takes the first expression and
    %   evaluates it by ITERATED FINITE DIFFERENCES on the lattice of shared
    %   index sets, rearranged with a discrete product rule so that no
    %   subtraction of nearly equal numbers remains. The derivation is given at
    %   localMeanComponents below. The plain alternating sum is available as
    %   route 'inclusion' for cross-checking, and route 'calculus' applies
    %   the three difference rules mechanically (localIteratedDifference)
    %   instead of the hand-derived forms. No route enumerates the 63 block
    %   subsets.
    %
    % TWO ROUTES FOR A CONTRAST COMPONENT, AND THE ORACLE'S ACCURACY
    %   The component of mu_1 - mu_2 on a support S is K_1 + K_2 - 2*C.
    %     'plain'   forms that expression. Its relative rounding error is
    %               about eps times its condition number
    %               (K_1 + K_2 + 2|C|)/|K_1 + K_2 - 2C|: measured at most
    %               7.9e-16 times the condition number over the reference
    %               cases in a Python-double evaluation (1.4e-4 at a
    %               condition number of 1.7e12, events correlated 1 - 1e-12).
    %     'paired'  completes the square on the pair second moments of the
    %               two events and differences that expression, with every
    %               input formed from differences of the two events first
    %               (localPairedContrast). It loses nothing when the events
    %               nearly coincide; it can lose a few digits when the two
    %               means differ by orders of magnitude.
    %   Each route reports the sum of the magnitudes of the terms it added,
    %   divided by the magnitude of its result. Per component the oracle
    %   keeps the route with the smaller ratio and reports that ratio as
    %   contrastConditionNumber. Over the 34 reference cases the kept ratio
    %   is at most 5.6 and the deviation from the 30-digit references at
    %   most 1.8e-15 (Python doubles). Double precision cannot deliver more
    %   than about eps times the reported ratio; a caller that needs a
    %   contrast at a larger ratio must use the stored references.
    %
    % SURFACE TARGETS (specification section 4)
    %   'population_marginal'  Q_e = E[sigma_ep^2 | z] = exp(2 ell_e + 2 s_W,e^2)
    %   'typical_person'       Q_e = exp(2 ell_e): a person whose log-SD
    %                          effect W is zero
    %   The two targets differ in the observation variance ONLY, by the factor
    %   exp(2 s_W,e^2) per event. The seven mean components, including the
    %   highest-order remainder, are the population components under both.
    %   A participant quantity (analysis 16) uses that participant's
    %   Q_ep = exp(2 [ell_e(z_p) + w_ep]) with the population mean components
    %   at z_p, and does not depend on the surface target.
    %
    % READINGS TAKEN WHERE THE SPECIFICATION LEAVES A CHOICE
    %   1. The product term for two moderators is the plain product z1*z2 of
    %      the supplied (standardized) values.
    %   2. The residual-contrast SD is sqrt(E_1 + E_2 - 2*C_POT) per single
    %      observation, with E_e = R_e + Q_e (section 4 and the last paragraphs
    %      of the section on stable evaluation).
    %   3. The single-observation ICCs set n_1 = n_2 = n_o = 1 for all three
    %      coefficient kinds (section 5).
    %   4. Fractional trial counts (a median of an even number of counts) enter
    %      the section 5 formulas as they are, with cross-covariance multiplier
    %      min(n_1, n_2)/(n_1*n_2). Section 1 calls this the effective-count
    %      projection. It is not the variance of an irregular observed mean.

    properties (Constant)
        % Order of the seven observed-scale components everywhere in this class.
        ComponentNames = {'P', 'O', 'T', 'PO', 'PT', 'OT', 'POT'};
        % The three coefficient kinds. In the toolbox's numbering (reference
        % manual, reltype): 1 = consistency (coefficient of equivalence,
        % occasions fixed), 2 = stability (trials fixed), 3 = combined
        % (equivalence and stability, neither facet fixed).
        KindNames = {'consistency', 'stability', 'combined'};
        % The paper's labels for the same three kinds, in the same order
        % (Rocha et al., 2026, Table 3): coefficient of equivalence, of
        % stability, and of equivalence and stability.
        KindLabels = {'CE', 'CS', 'CES'};
        % The nine difference-score components of R4 section 5.
        DifferenceComponentNames = {'P', 'O', 'T', 'PO', 'PT', 'OT', ...
            'remainder', 'observation1', 'observation2'};
    end

    methods (Static)

        function out = evaluate(params, design, z, varargin)
            % EVALUATE  Every group quantity at one moderator profile.
            %
            %   out = PsyRATGamma1516Oracle.evaluate(params, design, z)
            %   out = PsyRATGamma1516Oracle.evaluate(..., 'Target', target)
            %   out = PsyRATGamma1516Oracle.evaluate(..., 'Route', route)
            %
            %   params  struct of scalar parameter values with the Stan names
            %           b, b_dim, b_sigma, b_sigma_dim, sd_id, cor_id, sd_occ,
            %           sd_trl, sd_oid, sd_tid, sd_to, cor_o, cor_t, cor_po,
            %           cor_pt, cor_ot (see MODEL above).
            %   design  struct with ntrials = [n_1 n_2] (trials per event in the
            %           D-study) and nocc = n_o (occasions in the D-study).
            %   z       moderator values, 1 or 2 elements.
            %   target  'population_marginal' (default) or 'typical_person'.
            %   route   'difference' (default), 'inclusion', or 'calculus'.
            opts = localOptions(varargin, {'Target', 'Route'}, ...
                {'population_marginal', 'difference'});
            comp = PsyRATGamma1516Oracle.components(params, z, 'Route', opts.Route);
            switch opts.Target
                case 'population_marginal'
                    obsVar = comp.observationVariancePopulation;
                case 'typical_person'
                    obsVar = comp.observationVarianceTypical;
                otherwise
                    error('PsyRATGamma1516Oracle:target', ...
                        'Target must be population_marginal or typical_person.');
            end
            out = localAssemble(comp, obsVar, design.ntrials, design.nocc);
            out.target = opts.Target;
        end

        function out = participant(params, person, nocc, varargin)
            % PARTICIPANT  Every quantity of analysis 16 for one participant.
            %
            %   out = PsyRATGamma1516Oracle.participant(params, person, nocc)
            %
            %   person  struct with
            %     z            the participant's moderator values (1 or 2)
            %     scaleEffect  [w_1 w_2], the participant's log-SD effects of
            %                  the two events (Stan r_id(p, 3:4))
            %     cellCounts   2-by-K matrix: row e holds the participant's
            %                  trial counts of event e over the K occasions of
            %                  the design; 0 marks an occasion not attended
            %   nocc    the D-study number of occasions (the projection; it is
            %           not the number of occasions the participant attended)
            %
            %   Target (specification section 4): the six population mean
            %   components and the population remainder R_e, all at the
            %   participant's own z, with the participant's own observation
            %   variance Q_ep = exp(2*(ell_e(z_p) + w_ep)). This is not the
            %   variance decomposition conditional on every realized effect of
            %   the participant.
            %
            %   Trial counts (R4 section 1.4, owner ruling of 2026-11-16): for
            %   each event, the MEDIAN of the participant's counts over the
            %   occasions attended, not rounded.
            opts = localOptions(varargin, {'Route'}, {'difference'});
            comp = PsyRATGamma1516Oracle.components(params, person.z, 'Route', opts.Route);
            w = reshape(person.scaleEffect, 1, []);
            if numel(w) ~= 2 || any(~isfinite(w))
                error('PsyRATGamma1516Oracle:scaleEffect', ...
                    'scaleEffect must hold two finite log-SD effects.');
            end
            % Section 4: Q_ep = exp(2*[ell_e(z_p) + w_ep]).
            obsVar = exp(2 * (comp.logSigma + w));
            counts = PsyRATGamma1516Oracle.participantTrialCounts(person.cellCounts);
            out = localAssemble(comp, obsVar, counts, nocc);
            out.target = 'participant';
        end

        function comp = components(params, z, varargin)
            % COMPONENTS  Observed-scale components at one moderator profile.
            %
            %   comp = PsyRATGamma1516Oracle.components(params, z)
            %
            %   Returns a struct with
            %     alpha, logSigma   1-by-2 linear predictors (section 1)
            %     logVariance       6-by-2, v_{A,e} = Var(U_{A,e}); rows in
            %                       the order P, O, T, PO, PT, OT
            %     logCovariance     6-by-1, c_A = Cov(U_{A,1}, U_{A,2})
            %     totalLogVariance  1-by-2, V_e = sum over blocks of v_{A,e}
            %     mean              1-by-2, m_e = exp(alpha_e + V_e/2)
            %     eventVariance     2-by-7, K_{S,e} (section 2)
            %     covariance        1-by-7, C_S (section 3)
            %     contrastVariance  1-by-7, the component of mu_1 - mu_2 on
            %                       each support, by the better-conditioned of
            %                       the plain and the paired route
            %     contrastVariancePlain, contrastVariancePaired
            %                       the two routes separately
            %     contrastConditionNumber (and ...Plain, ...Paired)
            %                       1-by-7, sum of term magnitudes over the
            %                       magnitude of the result; 1 for an exact
            %                       zero
            %     contrastRoute     1-by-7 cell, the route kept per component
            %     totalVariance, totalCovariance, totalContrastVariance
            %                       variance of each conditional mean, their
            %                       covariance, and the variance of their
            %                       difference, from the lognormal second
            %                       moments directly (not from the components)
            %     observationVariancePopulation, observationVarianceTypical
            %                       1-by-2 (section 4)
            opts = localOptions(varargin, {'Route'}, {'difference'});
            p = localCheckParams(params);
            [alpha, logSigma, alphaDifference] = PsyRATGamma1516Oracle.linearPredictors(p, z);

            % Rows: P, O, T, PO, PT, OT. Columns: event 1, event 2.
            % Stan names: OID is occasion-by-person, TID is trial-by-person,
            % TO is trial-by-occasion.
            sd = [p.sd_id(1:2); p.sd_occ; p.sd_trl; p.sd_oid; p.sd_tid; p.sd_to];
            rho = [p.cor_id(1, 2); p.cor_o; p.cor_t; p.cor_po; p.cor_pt; p.cor_ot];

            % Section 2: v_{A,e} = Var(U_{A,e}).
            v = sd .^ 2;
            % Section 3: c_A = Cov(U_{A,1}, U_{A,2}) = rho_A * s_{A,1} * s_{A,2}.
            c = rho .* sd(:, 1) .* sd(:, 2);
            % Section 2: V_e = sum over blocks of v_{A,e}. The sum of the six
            % independent normal effects is normal with variance V_e, so the
            % marginal mean of mu_e is m_e = exp(alpha_e + V_e/2).
            V = sum(v, 1);
            m = exp(alpha + V / 2);

            eventVariance = zeros(2, 7);
            for e = 1:2
                % Section 2: prefactor m_e^2, log-scale second moments v_{A,e}.
                eventVariance(e, :) = localMeanComponents(v(:, e), m(e) ^ 2, opts.Route);
            end
            % Section 3: the same expressions with m_e^2 replaced by m_1*m_2
            % and v_{A,e} by c_A. Covariances may be negative and are not
            % clipped.
            covariance = localMeanComponents(c, m(1) * m(2), opts.Route);

            comp = struct();
            comp.z = reshape(z, 1, []);
            comp.route = opts.Route;
            comp.alpha = alpha;
            comp.logSigma = logSigma;
            comp.logVariance = v;
            comp.logCovariance = c;
            comp.totalLogVariance = V;
            comp.mean = m;
            comp.componentNames = PsyRATGamma1516Oracle.ComponentNames;
            comp.eventVariance = eventVariance;
            comp.covariance = covariance;
            % Section 3: K_{S,Delta} = K_{S,1} + K_{S,2} - 2*C_S, the variance
            % of the component of mu_1 - mu_2 supported on S.
            plain = eventVariance(1, :) + eventVariance(2, :) - 2 * covariance;
            plainSize = eventVariance(1, :) + eventVariance(2, :) + 2 * abs(covariance);
            plainCondition = localCondition(plainSize, plain);
            % The paired route (derivation at localPairedContrast).
            [paired, pairedCondition] = localPairedContrast(alphaDifference, alpha(2), sd, rho);
            usePaired = pairedCondition < plainCondition;
            contrast = plain;
            contrast(usePaired) = paired(usePaired);
            route = repmat({'plain'}, 1, 7);
            route(usePaired) = {'paired'};
            comp.contrastVariance = contrast;
            comp.contrastVariancePlain = plain;
            comp.contrastVariancePaired = paired;
            comp.contrastConditionNumber = min(plainCondition, pairedCondition);
            comp.contrastConditionNumberPlain = plainCondition;
            comp.contrastConditionNumberPaired = pairedCondition;
            comp.contrastRoute = route;
            % Totals, independent of the decomposition. Var(mu_e) for a
            % lognormal mu_e with log-variance V_e is m_e^2 * expm1(V_e), and
            % Cov(mu_1, mu_2) = m_1*m_2*expm1(sum of c_A) (section 3 with
            % S = {P, O, T}). The total of the contrast is the plain
            % expression and has the accuracy of the plain route.
            comp.totalVariance = m .^ 2 .* expm1(V);
            comp.totalCovariance = m(1) * m(2) * expm1(sum(c));
            comp.totalContrastVariance = comp.totalVariance(1) + comp.totalVariance(2) ...
                - 2 * comp.totalCovariance;
            % Section 4. With log sigma ~ N(ell, s_W^2), E[sigma^2] =
            % E[exp(2*log sigma)] = exp(2*ell + (2*s_W)^2/2) = exp(2*ell + 2*s_W^2).
            scaleSD = p.sd_id(3:4);
            comp.observationVariancePopulation = exp(2 * logSigma + 2 * scaleSD .^ 2);
            % A person whose log-SD effect is zero.
            comp.observationVarianceTypical = exp(2 * logSigma);
        end

        function out = coefficients(comp, obsVar, ntrials, nocc)
            % COEFFICIENTS  Projection (section 5), allocation, and coefficients.
            %
            %   out = PsyRATGamma1516Oracle.coefficients(comp, obsVar, ntrials, nocc)
            %
            %   comp     struct with eventVariance (2-by-7), covariance
            %            (1-by-7), and contrastVariance (1-by-7), as returned
            %            by components. If contrastVariance is absent it is
            %            formed as event 1 + event 2 - 2*covariance.
            %   obsVar   1-by-2 observation variances Q_1, Q_2
            %   ntrials  [n_1 n_2], positive, possibly fractional
            %   nocc     n_o, positive
            %
            %   Returns the projected contrast components (field projected)
            %   and, for each kind in KindNames, a struct with label (the
            %   paper's CE, CS, or CES), universe, relativeError,
            %   absoluteError, G, D, semRelative, semAbsolute, iccG, iccD.
            %
            %   A coefficient whose denominator is zero is undefined. That
            %   needs every mean variance and both observation variances to
            %   be zero (Q = exp(.) is positive unless it underflows), and it
            %   raises an error that says so instead of returning NaN.
            out = struct();
            [out.projected, kinds] = localAllocate(comp, obsVar, ntrials, nocc);
            % Section 5: the single-observation ICCs use n_1 = n_2 = n_o = 1.
            [~, oneEach] = localAllocate(comp, obsVar, [1 1], 1);
            names = PsyRATGamma1516Oracle.KindNames;
            labels = PsyRATGamma1516Oracle.KindLabels;
            for k = 1:numel(names)
                s = kinds.(names{k});
                one = oneEach.(names{k});
                if ~(s.universe + s.relative > 0) || ~(one.universe + one.relative > 0)
                    error('PsyRATGamma1516Oracle:degenerate', ...
                        ['Coefficients of kind ' names{k} ' (' labels{k} ') are undefined: ' ...
                        'the universe-score variance plus the relative error variance is not positive.']);
                end
                r = struct();
                r.label = labels{k};
                r.universe = s.universe;
                r.relativeError = s.relative;
                r.absoluteError = s.relative + s.extra;
                % Section 5: G = U/(U + A), D = U/(U + A + B).
                r.G = r.universe / (r.universe + r.relativeError);
                r.D = r.universe / (r.universe + r.absoluteError);
                % Section 5: relative SEM = sqrt(A), absolute SEM = sqrt(A + B).
                r.semRelative = sqrt(r.relativeError);
                r.semAbsolute = sqrt(r.absoluteError);
                r.iccG = one.universe / (one.universe + one.relative);
                r.iccD = one.universe / (one.universe + one.relative + one.extra);
                out.(names{k}) = r;
            end
        end

        function [alpha, logSigma, alphaDifference] = linearPredictors(params, z)
            % LINEARPREDICTORS  alpha_e(z) and ell_e(z) of section 1, and
            % alpha_1(z) - alpha_2(z).
            %
            %   The difference is formed from the differences of the two
            %   events' coefficients, term by term. Subtracting the two
            %   rounded sums instead would lose the difference when the
            %   events nearly coincide.
            %
            %   One moderator: the single term is z. Two moderators: the terms
            %   are z1, z2 and z1*z2. A slope vector is interleaved by event
            %   (Stan generated quantities: b_dim[2*j-2+e] is the slope of
            %   term j for event e), so the slopes of event e are the elements
            %   e, e+2, e+4, ...
            z = reshape(z, 1, []);
            if numel(z) == 1
                terms = z;
            elseif numel(z) == 2
                terms = [z(1), z(2), z(1) * z(2)];
            else
                error('PsyRATGamma1516Oracle:moderators', ...
                    'One or two moderator values are required.');
            end
            bdim = reshape(params.b_dim, 1, []);
            sdim = reshape(params.b_sigma_dim, 1, []);
            if numel(bdim) ~= 2 * numel(terms) || numel(sdim) ~= 2 * numel(terms)
                error('PsyRATGamma1516Oracle:slopes', ...
                    'Slope vectors must hold two entries per moderator term.');
            end
            b = reshape(params.b, 1, []);
            bs = reshape(params.b_sigma, 1, []);
            alpha = zeros(1, 2);
            logSigma = zeros(1, 2);
            for e = 1:2
                alpha(e) = b(e) + sum(bdim(e:2:end) .* terms);
                logSigma(e) = bs(e) + sum(sdim(e:2:end) .* terms);
            end
            alphaDifference = (b(1) - b(2)) + sum((bdim(1:2:end) - bdim(2:2:end)) .* terms);
        end

        function counts = participantTrialCounts(cellCounts)
            % PARTICIPANTTRIALCOUNTS  Median count over the occasions attended.
            %
            %   cellCounts  2-by-K: row e holds one participant's trial counts
            %               of event e over K occasions; 0 = not attended.
            %   counts      1-by-2, not rounded.
            %
            %   R4 section 1.4 (owner ruling of 2026-11-16). An occasion that
            %   was not attended does not enter as a count of zero.
            if size(cellCounts, 1) ~= 2
                error('PsyRATGamma1516Oracle:cellCounts', ...
                    'cellCounts must have one row per event.');
            end
            counts = [localMedianAttended(cellCounts(1, :)), ...
                localMedianAttended(cellCounts(2, :))];
        end

        function [groupCounts, participantCounts] = designCounts(cellCounts)
            % DESIGNCOUNTS  Trial counts that the default projection uses.
            %
            %   cellCounts         P-by-K-by-2 array: trials of participant p
            %                      at occasion k in event e; 0 = empty cell
            %   groupCounts        1-by-2. For each event, the median number
            %                      of trials per occupied cell over all
            %                      participants and occasions, rounded to the
            %                      nearest whole number with halves away from
            %                      zero (R4 section 4, check A2).
            %   participantCounts  P-by-2. For each participant and event,
            %                      the median over the occasions attended, not
            %                      rounded (R4 section 1.4).
            if ndims(cellCounts) ~= 3 || size(cellCounts, 3) ~= 2
                error('PsyRATGamma1516Oracle:cellCounts', ...
                    'cellCounts must be participants by occasions by 2.');
            end
            nPersons = size(cellCounts, 1);
            groupCounts = zeros(1, 2);
            participantCounts = zeros(nPersons, 2);
            for e = 1:2
                layer = cellCounts(:, :, e);
                occupied = layer(layer > 0);
                if isempty(occupied)
                    error('PsyRATGamma1516Oracle:emptyEvent', ...
                        'One event has no occupied cell, so its group trial count is undefined.');
                end
                % MATLAB's round rounds halves away from zero.
                groupCounts(e) = round(median(occupied));
                for q = 1:nPersons
                    participantCounts(q, e) = localMedianAttended(layer(q, :));
                end
            end
        end

        function counts = defaultGroupCounts(storedCounts)
            % DEFAULTGROUPCOUNTS  Trial counts of the default group projection
            % from the per-event counts that a result stores.
            %
            %   A result stores each event's median number of trials per
            %   occupied cell, which can end in one half. The default
            %   projection rounds it to the nearest whole number with halves
            %   away from zero (R4 section 4, check A2). The specification
            %   states that rounding and no floor.
            %
            %   DOMAIN. A median of positive whole counts over occupied cells
            %   is at least 1, so a stored count below 1 is outside the domain
            %   of the rule. It is refused here with an error. Production
            %   refuses it too: for analyses 15 and 16 the summary function
            %   stops with dynrel:badPerEventCounts for a count below 1,
            %   stored or supplied (observed through the public interface in
            %   run u12o-det-b; the condition confirmed by the coordinator
            %   from the interface's validation, 2026-11-19). An earlier
            %   version of this method floored such a count at 1, following
            %   the existing recovery helper's audit and the review of this
            %   unit; in production that floor cannot be reached below 1.
            storedCounts = reshape(storedCounts, 1, []);
            if numel(storedCounts) ~= 2 || any(~isfinite(storedCounts))
                error('PsyRATGamma1516Oracle:storedCounts', ...
                    'Two finite stored trial counts are required.');
            end
            if any(storedCounts < 1)
                error('PsyRATGamma1516Oracle:storedCountBelowOne', ...
                    ['A stored trial count below 1 is outside the domain of the group count rule: ' ...
                    'a median of positive whole counts over occupied cells is at least 1.']);
            end
            counts = round(storedCounts);
        end

    end
end

% =========================================================================
% Local functions
% =========================================================================

function K = localMeanComponents(c, scale, route)
% LOCALMEANCOMPONENTS  The seven components for one set of log-scale second
% moments c (6 values in the order P, O, T, PO, PT, OT) and one prefactor.
%
% DEFINITION (specification sections 2 and 3). Two conditional means that
% share exactly the facet indices in S (a subset of {P, O, T}) share exactly
% the blocks whose indices lie in S. Their covariance is
%     F(S) = scale * (f(S) - 1),   f(S) = exp(s(S)),
%     s(S) = sum of c_A over the blocks A contained in S,
% with scale = m_e^2 and c = v_{.,e} for one event, or scale = m_1*m_2 and
% c = the cross-event covariances. The component supported on S is the
% alternating sum
%     K_S = sum over B subset of S of (-1)^(|S|-|B|) F(B).
%
% ROUTE 'inclusion' evaluates that alternating sum as written. It subtracts
% nearly equal numbers when the log-scale variances are small.
%
% ROUTE 'difference' (the default) uses the fact that the alternating sum
% over a Boolean lattice is an iterated first difference. For a function g
% of a set S and a facet x not in S, write
%     (Dx g)(S) = g(S with x added) - g(S).
% Then K_S = scale * (Dx1 Dx2 ... f)(empty set) for S = {x1, x2, ...}; the
% constant -1 in F drops out of any difference. Three rules remove every
% subtraction. For any set function u,
%     (R1)  Dx exp(u)   = exp(u(S)) * expm1((Dx u)(S))
%     (R2)  Dx expm1(u) = exp(u(S)) * expm1((Dx u)(S))
%     (R3)  Dx (g*h)    = (Dx g)(S) * h(S with x) + g(S) * (Dx h)(S)
% (R1 and R2 follow from exp(a+d) - exp(a) = exp(a)*expm1(d); R3 is the
% product rule for a first difference.) The increment of s when a facet is
% added is the variance of its main-effect block plus those of the two-way
% blocks it forms with the facets already present:
%     dP(S) = (DP s)(S) = c_P + [O in S]*c_PO + [T in S]*c_PT, and so on.
%
% One facet, by (R1) at the empty set:
%     K_P/scale = expm1(c_P).
% Two facets. By (R1), (DP f)(S) = f(S)*expm1(dP(S)). Apply DO with (R3),
% using (R1) for f and (R2) for expm1(dP), whose increment under O is c_PO:
%     (DO DP f)(S) = f(S)*expm1(dO(S))*expm1(dP(S with O))
%                    + f(S)*exp(dP(S))*expm1(c_PO).                    (*)
% At the empty set: K_PO/scale = expm1(c_O)*expm1(c_P + c_PO)
%                               + exp(c_P)*expm1(c_PO).
% Three facets. Apply DT to (*) at the empty set with (R3). The factors and
% their differences under T are
%     f:                  1          -> difference expm1(c_T)
%     expm1(dO):          expm1(c_O) -> difference exp(c_O)*expm1(c_OT)
%     expm1(dP(. with O)): expm1(c_P + c_PO)
%                                    -> difference exp(c_P + c_PO)*expm1(c_PT)
%     exp(dP):            exp(c_P)   -> difference exp(c_P)*expm1(c_PT)
% which gives
%     K_POT/scale =
%         expm1(c_T) * [ expm1(c_O + c_OT)*expm1(c_P + c_PO + c_PT)
%                        + exp(c_P + c_PT)*expm1(c_PO) ]
%       + exp(c_O)*expm1(c_OT)*expm1(c_P + c_PO + c_PT)
%       + expm1(c_O)*exp(c_P + c_PO)*expm1(c_PT)
%       + exp(c_P)*expm1(c_PT)*expm1(c_PO).
% For variances (c >= 0) every term is nonnegative. For cross-event
% covariances the terms carry the signs of the c_A. With all two-way blocks
% at zero the last expression reduces to expm1(c_P)*expm1(c_O)*expm1(c_T),
% the example of specification section 2.
c = reshape(c, 1, []);
cP = c(1); cO = c(2); cT = c(3); cPO = c(4); cPT = c(5); cOT = c(6);
K = zeros(1, 7);
switch route
    case 'difference'
        aP = expm1(cP);  aO = expm1(cO);  aT = expm1(cT);
        aPO = expm1(cPO); aPT = expm1(cPT); aOT = expm1(cOT);
        K(1) = aP;
        K(2) = aO;
        K(3) = aT;
        K(4) = aO * expm1(cP + cPO) + exp(cP) * aPO;
        K(5) = aT * expm1(cP + cPT) + exp(cP) * aPT;
        K(6) = aT * expm1(cO + cOT) + exp(cO) * aOT;
        dP = expm1(cP + cPO + cPT);
        K(7) = aT * (expm1(cO + cOT) * dP + exp(cP + cPT) * aPO) ...
            + exp(cO) * aOT * dP ...
            + aO * exp(cP + cPO) * aPT ...
            + exp(cP) * aPT * aPO;
    case 'inclusion'
        % F(B)/scale for the seven nonempty subsets; F(empty) = 0.
        fP = expm1(cP);
        fO = expm1(cO);
        fT = expm1(cT);
        fPO = expm1(cP + cO + cPO);
        fPT = expm1(cP + cT + cPT);
        fOT = expm1(cO + cT + cOT);
        fPOT = expm1(cP + cO + cT + cPO + cPT + cOT);
        K(1) = fP;
        K(2) = fO;
        K(3) = fT;
        K(4) = fPO - fP - fO;
        K(5) = fPT - fP - fT;
        K(6) = fOT - fO - fT;
        K(7) = fPOT - fPO - fPT - fOT + fP + fO + fT;
    case 'calculus'
        % The same iterated differences, obtained by applying rules R1 to
        % R3 mechanically to the single atom exp(s(S)).
        f = localAdditive(0, c);
        supports = localSupports();
        for s = 1:7
            K(s) = localIteratedDifference(false, f, supports{s});
        end
    otherwise
        error('PsyRATGamma1516Oracle:route', ...
            'Route must be difference, inclusion, or calculus.');
end
K = scale * K;
end

function supports = localSupports()
% Facets (1 person, 2 occasion, 3 trial) in each of the seven supports, in
% the order P, O, T, PO, PT, OT, POT.
supports = {1, 2, 3, [1 2], [1 3], [2 3], [1 2 3]};
end

function ratio = localCondition(termSize, value)
% LOCALCONDITION  Sum of term magnitudes over the magnitude of the result:
% 1 where both are zero (an exact zero), Inf where only the result is zero.
ratio = ones(size(value));
nonzero = value ~= 0;
ratio(nonzero) = termSize(nonzero) ./ abs(value(nonzero));
ratio(~nonzero & termSize ~= 0) = Inf;
end

function [values, condition] = localPairedContrast(alphaDifference, alpha2, sd, rho)
% LOCALPAIREDCONTRAST  The seven components of mu_1 - mu_2 without the
% subtraction K_1 + K_2 - 2*C.
%
% DERIVATION (own; specification sections 2 and 3 supply only the pair
% second moments). For two cells that share exactly the facets in S, with
% a_e(S) = sum of v_{A,e} and c(S) = sum of c_A over the blocks inside S,
%     E[mu_e mu_e'] = m_e^2 exp(a_e(S)),   E[mu_1 mu_2'] = m_1 m_2 exp(c(S)).
% The pair covariance of the DIFFERENCE of the two means is therefore
%     F(S) = G(S) - (m_1 - m_2)^2,
%     G(S) = m_1^2 exp(a_1) + m_2^2 exp(a_2) - 2 m_1 m_2 exp(c).
% Put u_e(S) = m_e exp(a_e(S)/2). Completing the square,
%     G(S) = (u_1 - u_2)^2 + 2 u_1 u_2 (1 - exp(-D(S)/2)),
%     D(S) = a_1(S) + a_2(S) - 2 c(S) = sum over blocks inside S of d_A,
%     d_A  = Var(U_{A,1} - U_{A,2}) = (s_1 - s_2)^2 + 2 s_1 s_2 (1 - rho_A),
% the variance of the difference of the two events' log-scale effects of a
% block. With lambda(S) = log(u_1(S)/u_2(S)),
%     G(S) = m_2^2 exp(a_2(S)) * [ expm1(lambda(S))^2
%                                  - 2 exp(lambda(S)) expm1(-D(S)/2) ].
% a_2, lambda, and D are additive set functions of S:
%     a_2(S)    = sum of v_{A,2}
%     lambda(S) = lambda_0 + sum of (v_{A,1} - v_{A,2})/2,
%     lambda_0  = (alpha_1 - alpha_2) + (V_1 - V_2)/2
%     D(S)      = sum of d_A
% so G is a sum of two products of exp and expm1 of additive set functions,
% and the component on S is its iterated difference at the empty set (the
% constant (m_1 - m_2)^2 drops out), evaluated with rules R1 to R3 by
% localIteratedDifference.
%
% WHY IT IS STABLE WHEN THE EVENTS NEARLY COINCIDE. Nothing is subtracted
% between the events after rounding: v_1 - v_2 is formed as
% (s_1 - s_2)(s_1 + s_2), d_A from (s_1 - s_2) and (1 - rho_A), and
% alpha_1 - alpha_2 from the coefficient differences. Those subtractions of
% nearly equal doubles are exact or nearly so. The two products are then
% small because their factors are small, not because large terms cancel.
% When the two means differ by orders of magnitude the first product can
% partly cancel against the second; the reported ratio shows it and the
% caller (components) then keeps the plain route.
%
% sd is 6-by-2 (rows P, O, T, PO, PT, OT), rho 6-by-1.
s1 = reshape(sd(:, 1), 1, []);
s2 = reshape(sd(:, 2), 1, []);
r = reshape(rho, 1, []);
v2 = s2 .^ 2;
dv = (s1 - s2) .* (s1 + s2);                          % v_1 - v_2
d = (s1 - s2) .^ 2 + 2 * s1 .* s2 .* (1 - r);         % Var(U_1 - U_2)
lambda0 = alphaDifference + sum(dv) / 2;
scale = exp(2 * alpha2 + sum(v2));                    % m_2^2
a2 = localAdditive(0, v2);
lambda = localAdditive(lambda0, dv / 2);
a2PlusLambda = localAdditive(lambda0, v2 + dv / 2);
minusHalfD = localAdditive(0, -d / 2);
supports = localSupports();
values = zeros(1, 7);
termSize = zeros(1, 7);
for s = 1:7
    % exp(a_2) * expm1(lambda) * expm1(lambda)
    [first, firstSize] = localIteratedDifference([false, true, true], ...
        [a2, lambda, lambda], supports{s});
    % exp(a_2 + lambda) * expm1(-D/2)
    [second, secondSize] = localIteratedDifference([false, true], ...
        [a2PlusLambda, minusHalfD], supports{s});
    values(s) = scale * (first - 2 * second);
    termSize(s) = scale * (firstSize + 2 * secondSize);
end
condition = localCondition(termSize, values);
end

function f = localAdditive(constant, weights)
% LOCALADDITIVE  An additive set function on subsets S of the facets
% {1 person, 2 occasion, 3 trial}:
%     f(S) = constant + sum of the weights of the blocks contained in S.
% weights holds the six block weights in the order P, O, T, PO, PT, OT.
% Stored as the constant c, the three main weights m, and the symmetric
% 3-by-3 matrix p of pair weights (zero diagonal).
weights = reshape(weights, 1, []);
f = struct('c', constant, 'm', weights(1:3), 'p', zeros(3));
f.p(1, 2) = weights(4);
f.p(2, 1) = weights(4);
f.p(1, 3) = weights(5);
f.p(3, 1) = weights(5);
f.p(2, 3) = weights(6);
f.p(3, 2) = weights(6);
end

function g = localAdditiveDelta(f, x)
% f(S with x) - f(S) as a set function of S: the main weight of x, plus the
% weight of the pair block (x, y) for every facet y in S.
g = struct('c', f.m(x), 'm', f.p(x, :), 'p', zeros(3));
end

function g = localAdditiveShift(f, x)
% f(S with x) as a set function of S.
g = struct('c', f.c + f.m(x), 'm', f.m + f.p(x, :), 'p', f.p);
end

function [value, termSize] = localIteratedDifference(isExpm1, functions, facets)
% LOCALITERATEDDIFFERENCE  Iterated first difference, over the listed
% facets, of a product of atoms, evaluated at the empty set.
%
%   isExpm1    1-by-n logical: atom i is expm1(f_i) when true, exp(f_i)
%              when false
%   functions  1-by-n struct array of additive set functions (localAdditive)
%   facets     the facets to difference over, each once
%   value      the iterated difference
%   termSize   the sum of the magnitudes of the products that were added
%
% Rules (derived at localMeanComponents), for a facet x not yet added:
%   (R1) Dx exp(f)   = exp(f) * expm1(Dx f)
%   (R2) Dx expm1(f) = exp(f) * expm1(Dx f)
%   (R3) Dx (g_1 ... g_n) = sum over i of
%            g_1 ... g_(i-1) * (Dx g_i) * (g_(i+1) ... g_n with x added)
% Dx f of an additive set function is again additive (localAdditiveDelta),
% and so is f with x added (localAdditiveShift), so every term stays a
% product of atoms and the recursion closes. With no facet left, each atom
% is evaluated at the empty set, where an additive function equals its
% constant. No two terms are subtracted here; signs come only from expm1 of
% negative arguments.
if isempty(facets)
    value = 1;
    for i = 1:numel(functions)
        if isExpm1(i)
            value = value * expm1(functions(i).c);
        else
            value = value * exp(functions(i).c);
        end
    end
    termSize = abs(value);
    return
end
x = facets(1);
rest = facets(2:end);
n = numel(functions);
value = 0;
termSize = 0;
for i = 1:n
    increment = localAdditiveDelta(functions(i), x);
    if increment.c == 0 && all(increment.m == 0)
        % Dx f_i is identically zero: expm1 of it is zero, and so is the term.
        continue
    end
    newKinds = [isExpm1(1:i - 1), false, true, isExpm1(i + 1:n)];
    newFunctions = [functions(1:i - 1), functions(i), increment];
    for j = i + 1:n
        newFunctions(end + 1) = localAdditiveShift(functions(j), x); %#ok<AGROW>
    end
    [part, partSize] = localIteratedDifference(newKinds, newFunctions, rest);
    value = value + part;
    termSize = termSize + partSize;
end
end

function value = localMedianAttended(row)
% LOCALMEDIANATTENDED  Median of the positive entries of one row of counts.
% For an even number of attended occasions MATLAB's median is the mean of the
% two middle counts; it is kept as it is (R4 section 1.4: not rounded).
attended = row(row > 0);
if isempty(attended)
    error('PsyRATGamma1516Oracle:cellCounts', ...
        'The participant attended no occasion for one event.');
end
value = median(attended);
end

function [D, kinds] = localAllocate(comp, obsVar, ntrials, nocc)
% LOCALALLOCATE  Projected contrast components and their allocation.
%
% PROJECTION (specification section 5). The observed difference score of a
% person is the mean of event 1 over n_o occasions and the first n_1 levels
% of the ordered trial universe, minus the mean of event 2 over the same n_o
% occasions and the first n_2 trial levels. The two events therefore share
% min(n_1, n_2) trial levels and all n_o occasions (section 1).
%
% For a component supported on S with event variances A_S, B_S and
% cross-event covariance C_S:
%   - a variance term is divided by the number of independent levels that
%     the average runs over: n_e for a trial-indexed component, n_o for an
%     occasion-indexed one, both for one indexed by trial and occasion;
%   - the covariance term of a trial-indexed component is multiplied by
%     h = min(n_1, n_2)/(n_1*n_2): of the n_1*n_2 pairs of trial levels of
%     the two averages, min(n_1, n_2) are the same level and covary, and
%     the others do not (section 5, first paragraph).
% The residual slot is E_e = R_e + Q_e (section 4): the highest-order mean
% component and the observation variance, each exactly once. Observation
% errors of the two events are independent, so the cross-event residual
% covariance is C_POT alone.
%
% REGROUPING AROUND THE CONTRAST. With h = min(n_1, n_2)/(n_1*n_2), which is
% 1/max(n_1, n_2),
%     A/n_1 + B/n_2 - 2*h*C = h*(A + B - 2*C) + A*(1/n_1 - h) + B*(1/n_2 - h).
% The first term is the contrast component K over the shared levels; the
% other two are each event's own variance over the levels the other event
% does not have (one of them is zero). This is the same number as the
% section 5 expression, and it lets the projection use the contrast as
% components supplies it, so that the accuracy of the paired route is kept.
% The observation variances are added afterward and are never subtracted.
A = comp.eventVariance(1, :);
B = comp.eventVariance(2, :);
if isfield(comp, 'contrastVariance')
    K = comp.contrastVariance;
else
    K = A + B - 2 * comp.covariance;
end
obsVar = reshape(obsVar, 1, []);
ntrials = reshape(ntrials, 1, []);
if numel(ntrials) ~= 2 || any(~(ntrials > 0)) || any(~isfinite(ntrials))
    error('PsyRATGamma1516Oracle:ntrials', ...
        'ntrials must hold two positive finite trial counts.');
end
if ~isscalar(nocc) || ~(nocc > 0) || ~isfinite(nocc)
    error('PsyRATGamma1516Oracle:nocc', ...
        'nocc must be one positive finite number of occasions.');
end
if numel(obsVar) ~= 2 || any(~(obsVar >= 0))
    error('PsyRATGamma1516Oracle:obsVar', ...
        'Two nonnegative observation variances are required.');
end
n1 = ntrials(1);
n2 = ntrials(2);
nmax = max(n1, n2);
h = 1 / nmax;
w1 = (nmax - n1) / (n1 * nmax);      % 1/n_1 - h, exactly zero when n_1 is the larger
w2 = (nmax - n2) / (n2 * nmax);      % 1/n_2 - h

D = struct();
D.P = K(1);
D.O = K(2) / nocc;
D.T = h * K(3) + A(3) * w1 + B(3) * w2;
D.PO = K(4) / nocc;
D.PT = h * K(5) + A(5) * w1 + B(5) * w2;
D.OT = (h * K(6) + A(6) * w1 + B(6) * w2) / nocc;
D.E = (h * K(7) + A(7) * w1 + B(7) * w2 + obsVar(1) / n1 + obsVar(2) / n2) / nocc;

% ALLOCATION (specification section 5, table; Rocha et al., 2026, Table 3 as
% stated in SCIENTIFIC_FORMULA_AUDIT.md, section 4).
%
% A facet that is FIXED in the universe of generalization keeps the same
% conditions on every replication of the measurement. Its main effect is then
% a constant for every person and is no error, and its interaction with
% persons belongs to the person's universe score. A RANDOM facet is sampled
% anew: its interaction with persons is relative error, and its main effect
% and its interaction with the other facet shift every person alike, which
% is error for absolute decisions only.
%
%   consistency (occasions fixed, trials random)
%       universe = D_P + D_PO; relative = D_PT + D_E; extra = D_T + D_OT
%   stability (trials fixed, occasions random)
%       universe = D_P + D_PT; relative = D_PO + D_E; extra = D_O + D_OT
%   combined (both random)
%       universe = D_P; relative = D_PT + D_PO + D_E;
%       extra = D_T + D_O + D_OT
% Absolute error = relative + extra.
kinds = struct();
kinds.consistency = struct('universe', D.P + D.PO, ...
    'relative', D.PT + D.E, 'extra', D.T + D.OT);
kinds.stability = struct('universe', D.P + D.PT, ...
    'relative', D.PO + D.E, 'extra', D.O + D.OT);
kinds.combined = struct('universe', D.P, ...
    'relative', D.PT + D.PO + D.E, 'extra', D.T + D.O + D.OT);
end

function out = localAssemble(comp, obsVar, ntrials, nocc)
% LOCALASSEMBLE  One flat result struct for a profile and a design.
out = comp;
out.ntrials = reshape(ntrials, 1, []);
out.nocc = nocc;
out.observationVariance = reshape(obsVar, 1, []);
% Section 4: residual slot E_e = R_e + Q_e, cross-event residual C_E = C_POT.
out.remainder = reshape(comp.eventVariance(:, 7), 1, []);
out.residualVariance = out.remainder + out.observationVariance;
out.residualCovariance = comp.covariance(7);
% Raw residual contrast per single observation: E_1 + E_2 - 2*C_POT, which is
% the remainder contrast plus Q_1 + Q_2.
out.residualContrastVariance = comp.contrastVariance(7) ...
    + out.observationVariance(1) + out.observationVariance(2);
out.residualContrastSD = sqrt(out.residualContrastVariance);
% R4 section 5: person, the five facet components, the highest-order
% remainder (all of the difference score), and the two observation variances.
out.differenceComponentNames = PsyRATGamma1516Oracle.DifferenceComponentNames;
out.differenceComponents = [comp.contrastVariance, out.observationVariance];
coef = PsyRATGamma1516Oracle.coefficients(comp, out.observationVariance, ntrials, nocc);
out.projected = coef.projected;
out.consistency = coef.consistency;
out.stability = coef.stability;
out.combined = coef.combined;
end

function p = localCheckParams(params)
% LOCALCHECKPARAMS  Shape and range checks; returns row vectors.
required = {'b', 'b_dim', 'b_sigma', 'b_sigma_dim', 'sd_id', 'cor_id', ...
    'sd_occ', 'sd_trl', 'sd_oid', 'sd_tid', 'sd_to', ...
    'cor_o', 'cor_t', 'cor_po', 'cor_pt', 'cor_ot'};
for k = 1:numel(required)
    if ~isfield(params, required{k})
        error('PsyRATGamma1516Oracle:params', ...
            ['Missing parameter field ' required{k} '.']);
    end
end
p = params;
pairs = {'b', 'b_sigma', 'sd_occ', 'sd_trl', 'sd_oid', 'sd_tid', 'sd_to'};
for k = 1:numel(pairs)
    value = reshape(double(params.(pairs{k})), 1, []);
    if numel(value) ~= 2 || any(~isfinite(value))
        error('PsyRATGamma1516Oracle:params', ...
            ['Field ' pairs{k} ' must hold two finite values.']);
    end
    p.(pairs{k}) = value;
end
p.sd_id = reshape(double(params.sd_id), 1, []);
if numel(p.sd_id) ~= 4 || any(~isfinite(p.sd_id))
    error('PsyRATGamma1516Oracle:params', 'Field sd_id must hold four finite values.');
end
allSD = [p.sd_id, p.sd_occ, p.sd_trl, p.sd_oid, p.sd_tid, p.sd_to];
if any(allSD < 0)
    error('PsyRATGamma1516Oracle:params', 'Standard deviations must be nonnegative.');
end
if ~isequal(size(params.cor_id), [4 4])
    error('PsyRATGamma1516Oracle:params', 'Field cor_id must be 4 by 4.');
end
scalars = {'cor_o', 'cor_t', 'cor_po', 'cor_pt', 'cor_ot'};
rho = params.cor_id(1, 2);
for k = 1:numel(scalars)
    value = params.(scalars{k});
    if ~isscalar(value)
        error('PsyRATGamma1516Oracle:params', ...
            ['Field ' scalars{k} ' must be a scalar.']);
    end
    rho(end + 1) = value; %#ok<AGROW>
end
if any(~isfinite(rho)) || any(abs(rho) > 1)
    error('PsyRATGamma1516Oracle:params', 'Correlations must lie in [-1, 1].');
end
end

function opts = localOptions(args, names, defaults)
% LOCALOPTIONS  Minimal name-value parser (exact, case-sensitive names).
opts = struct();
for k = 1:numel(names)
    opts.(names{k}) = defaults{k};
end
if mod(numel(args), 2) ~= 0
    error('PsyRATGamma1516Oracle:options', 'Options must be name-value pairs.');
end
for k = 1:2:numel(args)
    name = args{k};
    if ~(ischar(name) || isstring(name)) || ~any(strcmp(char(name), names))
        error('PsyRATGamma1516Oracle:options', 'Unknown option name.');
    end
    opts.(char(name)) = char(args{k + 1});
end
end
