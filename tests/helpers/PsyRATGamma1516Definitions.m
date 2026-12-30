classdef PsyRATGamma1516Definitions
    % PsyRATGamma1516Definitions  Monte Carlo estimators of the reported
    % quantities of Gamma analyses 15 and 16, computed from the DEFINITIONS by
    % simulating the measurement procedure. No closed form of a variance
    % component, an error variance, or a coefficient appears in this file.
    %
    % SCOPE: WHAT AGREEMENT WITH THESE ESTIMATES ESTABLISHES, AND WHAT IT
    % CANNOT
    %   Establishes: that a closed form (the oracle's allocation of
    %   components to universe score, relative error, and absolute error,
    %   its projection to a D-study, and its components) follows from the
    %   probability model and the measurement procedure stated below, to
    %   the resolution of the simulation, and only where the outcome is
    %   "agree" and not "not evaluable" (see EVALUABILITY).
    %   Cannot establish: that the model and the procedure simulated here
    %   are the right definitions. This class shares these choices with the
    %   oracle, the reference generator, and production, through the
    %   derivation document; the independent evidence each would need is
    %   listed in the header of PsyRATGamma1516Oracle.m:
    %      1. which facet is fixed for CE (consistency), CS (stability), and
    %         CES (combined);
    %      2. the conditional-mean surface plus E[sigma^2] as the target;
    %      3. independent observation errors across events and one
    %         observation variance in the residual;
    %      4. the three observation-variance targets, with location effects
    %         not conditioned on a fixed scale effect;
    %      5. trial levels shared across events by ordinal position, the
    %         first n_e levels used, overlap min(n_1, n_2);
    %      6. trial and person-by-trial effects shared across occasions;
    %      7. the trial-count rules (median over attended occasions; no
    %         simulation exists for a fractional count);
    %      8. one n_o for both events, supplied as the projection;
    %      9. single-observation quantities as the design with all counts 1;
    %     10. population-level parameters as the inputs;
    %     11. the uncentered product z1*z2 as the third moderator term;
    %     12. evaluation at one parameter set (the summary over posterior
    %         draws is outside this class).
    %
    % PURPOSE (R4 specification, section 4, check A3)
    %   PsyRATGamma1516Oracle evaluates closed forms. Those closed forms could
    %   agree with the production calculators and still be wrong if both
    %   allocate a component to the wrong variance or use a wrong formula.
    %   This class ties the closed forms to the definitions instead of to any
    %   code: it draws persons, occasions, trials, their interactions, and the
    %   Gamma observations from the model at given parameter values, forms the
    %   observed difference score of the D-study, and estimates
    %     - the universe-score variance,
    %     - the relative and the absolute error variance,
    %     - the seven observed-scale mean components of each event, of their
    %       covariance, and of the event contrast, and the observation
    %       variances,
    %   each with a standard error from independent replicates.
    %
    % INDEPENDENCE
    %   This file calls no toolbox function and does not call the oracle. It
    %   was written from documentation/gamma_dynamic_twofacet_derivation.md,
    %   section 1 (the probability model and the sharing of indices), and from
    %   the definitions of universe score and error in generalizability theory
    %   stated below. The production calculators were not opened; the list of
    %   files consulted and not consulted is in PsyRATGamma1516Oracle.m and
    %   applies to this file as well. tests/TestGamma1516Oracle.m scans this
    %   file, with comments removed, for calls. That scan relies on one
    %   convention: no string literal in this file contains a percent sign.
    %
    % THE MEASUREMENT PROCEDURE (derivation section 1)
    %   For event e, person p, occasion o, trial level t:
    %     log mu = alpha_e(z) + U_P(p) + U_O(o) + U_T(t)
    %              + U_PO(p,o) + U_PT(p,t) + U_OT(o,t)
    %     log sigma = ell_e(z) + W_e(p)
    %     Y ~ Gamma(shape (mu/sigma)^2, rate mu/sigma^2)
    %   Every effect is a pair (event 1, event 2), bivariate normal with mean
    %   zero; blocks and levels are independent. The person block is jointly
    %   normal in (U_P1, U_P2, W_1, W_2). The two events are observed at the
    %   SAME occasions and at the SAME ordered trial levels: event e uses the
    %   first n_e trial levels, so min(n_1, n_2) levels are shared.
    %   The observed difference score of a person is
    %     X = mean over o and t <= n_1 of Y_1  -  mean over o and t <= n_2 of Y_2.
    %
    % DEFINITIONS OF THE THREE VARIANCES
    %   A universe of generalization declares each of the two facets
    %   (occasions, trials) FIXED or RANDOM. A replication of the measurement
    %   keeps the conditions of a fixed facet and draws new conditions of a
    %   random facet (and new observation errors).
    %     consistency  occasions fixed, trials random
    %                  (coefficient of equivalence, internal consistency)
    %     stability    trials fixed, occasions random
    %                  (coefficient of stability, test-retest)
    %     combined     occasions and trials random
    %                  (coefficient of equivalence and stability)
    %   Let F be the conditions of the fixed facet and R those of the random
    %   facets in one replication. For person p:
    %     universe score      tau_p = E[X | p, F]
    %     absolute error      Delta_p = X - tau_p
    %     relative error      delta_p = Delta_p - E[Delta_p | R, F], where the
    %                         expectation is over persons: the part of the
    %                         error that every person measured under the same
    %                         conditions shares is removed
    %   and the three variances are
    %     universe-score variance  U   = E[ Var_p(tau_p | F) ]
    %     absolute error variance  s2A = E[ Var(X | p, F) ]
    %     relative error variance  s2R = s2A - E[ Var(E[Delta_p | R, F] | F) ]
    %   G = U/(U + s2R) is the generalizability coefficient and
    %   D = U/(U + s2A) the dependability coefficient.
    %
    % UNBIASED ESTIMATORS BY NESTED SIMULATION WITH INDEPENDENT INNER SAMPLES
    %   One simulated BLOCK draws the fixed conditions F once, two independent
    %   sets of random conditions (a and b), and J >= 2 persons. Every person
    %   is measured under both condition sets, with independent observation
    %   errors: X(j, a) and X(j, b). Given the person and F, the two scores of
    %   a person are independent replications (independent inner samples), so
    %   products of them are unbiased for squared conditional expectations
    %   and no variance is estimated from a squared noisy mean. With
    %   d(j) = X(j, a) - X(j, b):
    %     s2A-hat = mean over j of d(j)^2 / 2
    %         because E[(X(j,a) - X(j,b))^2] = 2 E[Var(X | p, F)]
    %     s2R-hat = sample variance over j of d(j), divided by 2
    %         because d(j) - d(k) removes what persons j and k share in each
    %         replication, and E[(d(j) - d(k))^2]/4 = s2A - (shared part)
    %     U-hat   = sample covariance over j of X(j, a) and X(j, b)
    %         because Cov over persons of two independent replications of the
    %         same person, within F, is the variance of tau_p within F
    %   Sample variances and covariances use the divisor J - 1. Each estimator
    %   is unbiased for its definition for every J >= 2. Blocks are
    %   independent and identically distributed. A REPLICATE is the mean of a
    %   fixed number of blocks; the standard error is taken from the spread of
    %   the replicate means (R4: 40 replicates, t distribution with 39 df).
    %
    % EVALUABILITY: WHEN THE t REFERENCE CAN BE USED, AND THE THIRD OUTCOME
    %   The block estimates are products of lognormal and Gamma quantities.
    %   They are right-skewed, and at parameter sets with large log-scale SDs
    %   (above all a large SD of the scale submodel) extremely so: block
    %   skewness in the hundreds, one block moving the grand mean by a
    %   sizable fraction of its standard error. The t reference and every
    %   stated detection probability then do not hold. A comparison
    %   therefore has THREE outcomes (method compare): "agree", "disagree",
    %   and "not evaluable". "Not evaluable" is never a pass. It is returned
    %   when a diagnostic of the run exceeds a limit (evaluabilityLimits),
    %   whatever the statistic is.
    %     Diagnostics, per target (field diagnostics of every estimate):
    %       blockSD               SD of one block estimate
    %       blockRelativeSD       blockSD over the magnitude of the estimate
    %       blockSkewness, blockExcessKurtosis
    %       grandMeanSkewness     blockSkewness/sqrt(total blocks)
    %       largestBlockZ         largest |block - mean| in block SDs
    %       largestBlockInfluence largestBlockZ/sqrt(total blocks): the
    %                             number of standard errors by which the
    %                             single most extreme block moves the mean
    %     What governs the error of the t reference is the skewness of the
    %     grand mean, g = blockSkewness/sqrt(N): to first order it does not
    %     depend on how the N blocks are split into replicates. More
    %     replicates lower the critical value and steady the SE; they do
    %     not make a heavy-tailed run evaluable. More blocks do (sizeFromPilot).
    %     A bootstrap-t was considered and not adopted: a tail level near
    %     7e-6 cannot be calibrated by resampling at an affordable number of
    %     resamples, and resampling cannot see the part of the tail that the
    %     run did not sample, which is the failure at issue. The replicate
    %     count stays an option (default 40, the count R4 fixes).
    %     The limits and the simulations behind them are in
    %     evaluabilityLimits and in tests/fixtures/gamma1516_oracle/
    %     limit_gamma1516_definitions_tails.py (output recorded beside it).
    %
    % COMPONENTS AS VARIANCES OF CONDITIONAL MEANS
    %   The component of a conditional mean supported on a set S of the
    %   facets {person, occasion, trial} is the variance of the S-interaction
    %   term of its analysis-of-variance (Hoeffding) decomposition. A block
    %   draws two persons, two occasions, and two trial levels and evaluates
    %   the conditional mean at the eight cells. Let L(c) be the contrast that
    %   takes first differences over every facet in S, evaluated with the
    %   remaining facets at the level combination c, and let c' be the
    %   combination with every remaining level changed. Two cells covary
    %   through exactly the effects whose indices they share, so
    %     E[ L_e(c) * L_f(c') ] = 2^|S| * (component of events e and f on S).
    %   L(c) and L(c') share no cell, so the product is an unbiased estimate
    %   without a noise correction. Observation variances use two independent
    %   Gamma draws at the same cell: E[(Y - Y')^2]/2 = E[sigma^2].
    %
    % RANDOM NUMBERS
    %   Every draw comes from an explicit RandStream created from the seed
    %   passed in. The global stream is never read or changed. Gamma variates
    %   are generated here (gammaDraws) because the base MATLAB generators for
    %   Gamma variates do not take a stream argument.

    methods (Static)

        function est = universeVariances(params, z, ntrials, nocc, kind, varargin)
            % UNIVERSEVARIANCES  Monte Carlo universe-score, relative, and
            % absolute error variance of the observed difference score.
            %
            %   est = PsyRATGamma1516Definitions.universeVariances( ...
            %       params, z, ntrials, nocc, kind, 'Seed', seed, ...)
            %
            %   params   struct with the Stan names (see the oracle's header)
            %   z        moderator values, 1 or 2 elements
            %   ntrials  [n_1 n_2], positive whole numbers
            %   nocc     n_o, a positive whole number
            %   kind     'consistency', 'stability', or 'combined'
            %
            %   Options
            %     'Seed'                required; seed of the RandStream
            %     'Replicates'          default 40
            %     'BlocksPerReplicate'  default 5000
            %     'PersonsPerBlock'     default 2
            %     'ScaleEffect'         'population' (default): the log-SD
            %                           effects W are drawn with the person
            %                           block. A 1-by-2 vector fixes them at
            %                           those values for every simulated
            %                           person: [0 0] is the typical person,
            %                           [w_1 w_2] a participant of analysis 16.
            %                           The location effects stay population
            %                           draws (derivation section 4).
            %
            %   Output struct
            %     names       {'universe', 'relativeError', 'absoluteError'}
            %     mean        1-by-3 mean of the replicate means
            %     se          1-by-3 standard error of that mean
            %     replicates  R-by-3 replicate means
            %     blockSD     1-by-3 standard deviation of one block estimate
            %     diagnostics struct of 1-by-3 arrays (see EVALUABILITY)
            %     totalBlocks number of blocks in the run
            %     evaluable   1-by-3 logical: the diagnostics are within
            %                 evaluabilityLimits
            %     reason      1-by-3 cell: why a target is not evaluable
            %     kind, kindLabel   the kind and the paper's label (CE, CS,
            %                 or CES)
            %     settings    the options used
            opts = localOptions(varargin, ...
                {'Seed', 'Replicates', 'BlocksPerReplicate', 'PersonsPerBlock', 'ScaleEffect'}, ...
                {[], 40, 5000, 2, 'population'});
            localRequireSeed(opts.Seed);
            localRequireWhole(ntrials, 2, 'ntrials');
            localRequireWhole(nocc, 1, 'nocc');
            localRequireWhole(opts.PersonsPerBlock, 1, 'PersonsPerBlock');
            if opts.PersonsPerBlock < 2
                error('PsyRATGamma1516Definitions:persons', ...
                    'At least two persons per block are required.');
            end
            model = localModel(params, z, opts.ScaleEffect);
            design = struct('ntrials', reshape(ntrials, 1, []), 'nocc', nocc, ...
                'persons', opts.PersonsPerBlock, ...
                'fixedOccasions', false, 'fixedTrials', false);
            switch kind
                case 'consistency'
                    design.fixedOccasions = true;
                    kindLabel = 'CE';
                case 'stability'
                    design.fixedTrials = true;
                    kindLabel = 'CS';
                case 'combined'
                    % neither facet is fixed
                    kindLabel = 'CES';
                otherwise
                    error('PsyRATGamma1516Definitions:kind', ...
                        'kind must be consistency, stability, or combined.');
            end

            stream = RandStream('mt19937ar', 'Seed', opts.Seed);
            R = opts.Replicates;
            nPer = opts.BlocksPerReplicate;
            % Blocks simulated together: bounded so that one array holds
            % roughly a million elements.
            cellsPerBlock = design.persons * 2 * nocc * max(ntrials);
            chunk = max(1, min(nPer, floor(1e6 / cellsPerBlock)));
            reps = zeros(R, 3);
            moments = [];
            for r = 1:R
                acc = zeros(1, 3);
                done = 0;
                while done < nPer
                    nb = min(chunk, nPer - done);
                    X = localSimulateScores(stream, model, design, nb);
                    block = localBlockEstimates(X);     % nb-by-3
                    acc = acc + sum(block, 1);
                    moments = localAccumulate(moments, block);
                    done = done + nb;
                end
                reps(r, :) = acc / nPer;
            end
            est = struct();
            est.names = {'universe', 'relativeError', 'absoluteError'};
            est.mean = mean(reps, 1);
            est.se = std(reps, 0, 1) / sqrt(R);
            est.replicates = reps;
            est.diagnostics = localDiagnostics(moments);
            est.blockSD = est.diagnostics.blockSD;
            est.totalBlocks = R * nPer;
            [est.evaluable, est.reason] = localEvaluable(est.se, est.diagnostics, ...
                PsyRATGamma1516Definitions.evaluabilityLimits());
            est.kind = kind;
            est.kindLabel = kindLabel;
            est.settings = opts;
        end

        function est = componentVariances(params, z, varargin)
            % COMPONENTVARIANCES  Monte Carlo observed-scale components.
            %
            %   est = PsyRATGamma1516Definitions.componentVariances( ...
            %       params, z, 'Seed', seed, ...)
            %
            %   Options: 'Seed' (required), 'Replicates' (40),
            %   'BlocksPerReplicate' (10000), 'ScaleEffect' ('population' or
            %   a 1-by-2 vector, as in universeVariances).
            %
            %   Output struct; every field holds mean, se, replicates,
            %   diagnostics, evaluable, and reason (see EVALUABILITY):
            %     eventVariance        2-by-7 (events by components)
            %     covariance           1-by-7 cross-event covariance
            %     contrastVariance     1-by-7 components of mu_1 - mu_2
            %     observationVariance  1-by-2
            %   Component order: P, O, T, PO, PT, OT, POT.
            opts = localOptions(varargin, ...
                {'Seed', 'Replicates', 'BlocksPerReplicate', 'ScaleEffect'}, ...
                {[], 40, 10000, 'population'});
            localRequireSeed(opts.Seed);
            model = localModel(params, z, opts.ScaleEffect);
            stream = RandStream('mt19937ar', 'Seed', opts.Seed);
            R = opts.Replicates;
            nPer = opts.BlocksPerReplicate;
            chunk = max(1, min(nPer, 50000));
            % Columns: 7 event-1 components, 7 event-2 components, 7
            % covariances, 7 contrast components, 2 observation variances.
            reps = zeros(R, 30);
            moments = [];
            for r = 1:R
                acc = zeros(1, 30);
                done = 0;
                while done < nPer
                    nb = min(chunk, nPer - done);
                    block = localSimulateComponents(stream, model, nb);   % nb-by-30
                    acc = acc + sum(block, 1);
                    moments = localAccumulate(moments, block);
                    done = done + nb;
                end
                reps(r, :) = acc / nPer;
            end
            m = mean(reps, 1);
            s = std(reps, 0, 1) / sqrt(R);
            diagnostics = localDiagnostics(moments);
            [evaluable, reason] = localEvaluable(s, diagnostics, ...
                PsyRATGamma1516Definitions.evaluabilityLimits());
            est = struct();
            est.componentNames = {'P', 'O', 'T', 'PO', 'PT', 'OT', 'POT'};
            est.eventVariance = localPack(m, s, reps, diagnostics, evaluable, reason, 1:14, [7 2]);
            est.covariance = localPack(m, s, reps, diagnostics, evaluable, reason, 15:21, [1 7]);
            est.contrastVariance = localPack(m, s, reps, diagnostics, evaluable, reason, 22:28, [1 7]);
            est.observationVariance = localPack(m, s, reps, diagnostics, evaluable, reason, 29:30, [1 2]);
            est.totalBlocks = R * nPer;
            est.settings = opts;
        end

        function d = blockDiagnostics(blocks, rowsPerBatch)
            % BLOCKDIAGNOSTICS  The diagnostics of EVALUABILITY for a matrix
            % of block estimates (one column per target), accumulated in
            % batches of rowsPerBatch rows exactly as the simulations
            % accumulate them. For callers that hold their own block
            % estimates, and for testing the running sums.
            moments = [];
            for first = 1:rowsPerBatch:size(blocks, 1)
                last = min(first + rowsPerBatch - 1, size(blocks, 1));
                moments = localAccumulate(moments, blocks(first:last, :));
            end
            d = localDiagnostics(moments);
        end

        function limits = evaluabilityLimits()
            % EVALUABILITYLIMITS  Limits beyond which a comparison is "not
            % evaluable".
            %
            %   maxGrandMeanSkewness = 0.02
            %     g = blockSkewness/sqrt(total blocks). With replicate means
            %     of that skewness and a Gamma shape (the mildest tail a
            %     positive skewness allows), the frequency of
            %     |statistic| > critical value at the two-sided level
            %     0.001/150 was, in units of that level (part A of the
            %     simulation script; 1e8 trials for 40 replicates, 3e7 for
            %     200; simulation error 0.04 to 0.5):
            %         g        0     0.005  0.01   0.02   0.05   0.10   0.20
            %         R = 40   1.00  0.95   1.02   1.19   1.56   4.18   23.6
            %         R = 200  1.01  1.01   1.04   1.10   2.04   7.27   45.3
            %     At g = 0.02 the level is exceeded by about a fifth, so a
            %     family level stated as 0.001 is at most about 0.0012; at
            %     0.05 it is exceeded by a half to a factor of two. The limit
            %     is the largest tabulated value at which the stated level
            %     is honest to within a quarter. Two hundred replicates are
            %     no better than forty at the same g (worse from 0.05 on),
            %     which is why the remedy offered is more blocks and not
            %     more replicates.
            %   maxLargestBlockInfluence = 0.25
            %     The sample skewness is itself unreliable when the tail is
            %     heavy: it is driven by the few largest blocks and is too
            %     small while the tail has not been sampled (part B:
            %     lognormal blocks with a true g of 0.33 gave a median
            %     estimate of 0.14). The influence of the largest block
            %     does not depend on a third moment. For normal blocks it
            %     is about sqrt(2*log(N))/sqrt(N) (0.008 at N = 400,000).
            %     In part B (lognormal blocks, N = 10,000, nominal level
            %     0.001) the two limits together called a run evaluable in
            %     all trials at block skewness 0.95 and in 0.97 of the
            %     trials at 1.75, with rejections of a correct value at
            %     1.03 and 1.05 times the nominal level among them, and in
            %     none of the trials at block skewness 3.3, 6.2, or 33. A
            %     skewness limit of 0.05 instead would have called 0.36 of
            %     the trials at block skewness 6.2 evaluable, with
            %     rejections at 1.8 times the nominal level. In that
            %     simulation the skewness limit did the work: with it in
            %     force, an influence limit of 0.25 and one of 0.50 gave
            %     the same result, and 0.10 excluded a third of the runs at
            %     block skewness 1.75 without improving the level. The
            %     influence limit is therefore a second safeguard for tails
            %     heavier than lognormal, set where it does not exclude
            %     runs with light tails; the simulation does not show that
            %     it is needed.
            %   The limits bound the error of the reference distribution;
            %   they do not make it exact. Part A assumes a Gamma shape for
            %   the replicate means, and part B was run at a moderate tail
            %   level (0.001) because a block-level simulation at 0.001/150
            %   is not affordable.
            limits = struct('maxGrandMeanSkewness', 0.02, ...
                'maxLargestBlockInfluence', 0.25);
        end

        function result = compare(values, est, crit, varargin)
            % COMPARE  Three-valued comparison of closed-form values with
            % Monte Carlo estimates.
            %
            %   result = PsyRATGamma1516Definitions.compare(values, est, crit)
            %   result = PsyRATGamma1516Definitions.compare(values, est, crit, limits)
            %
            %   values  closed-form values, same size as est.mean
            %   est     a struct with mean, se, and diagnostics (an output of
            %           universeVariances, or one field of the output of
            %           componentVariances)
            %   crit    critical value in standard errors (criticalValue)
            %   limits  optional; default evaluabilityLimits()
            %
            %   result.statistic        (values - est.mean)./est.se
            %   result.outcome          cell of 'agree', 'disagree', or
            %                           'not evaluable'
            %   result.evaluable        logical
            %   result.reason           cell: why a target is not evaluable
            %   result.blockRelativeSD  block SD over the magnitude of the
            %                           closed-form value
            %
            %   "Not evaluable" takes precedence over the statistic: when a
            %   limit is exceeded neither a small nor a large statistic
            %   means anything. A standard error of exactly zero (every
            %   block equal, as for a component that is identically zero)
            %   is evaluable by direct comparison: "agree" when the value
            %   equals the estimate to 1e-12 of its magnitude or of 1,
            %   "disagree" otherwise.
            if isempty(varargin)
                limits = PsyRATGamma1516Definitions.evaluabilityLimits();
            else
                limits = varargin{1};
            end
            if ~isequal(size(values), size(est.mean))
                error('PsyRATGamma1516Definitions:compare', ...
                    'values and the estimates must have the same size.');
            end
            [evaluable, reason] = localEvaluable(est.se, est.diagnostics, limits);
            statistic = (values - est.mean) ./ est.se;
            outcome = cell(size(values));
            for k = 1:numel(values)
                if ~isfinite(values(k)) || ~isfinite(est.mean(k))
                    evaluable(k) = false;
                    reason{k} = 'the oracle value or Monte Carlo mean is nonfinite';
                end
                if ~evaluable(k)
                    outcome{k} = 'not evaluable';
                elseif est.se(k) == 0
                    if abs(values(k) - est.mean(k)) <= 1e-12 * max(1, abs(est.mean(k)))
                        outcome{k} = 'agree';
                        statistic(k) = 0;
                    else
                        outcome{k} = 'disagree';
                        statistic(k) = Inf;
                    end
                elseif abs(statistic(k)) <= crit
                    outcome{k} = 'agree';
                else
                    outcome{k} = 'disagree';
                end
            end
            result = struct();
            result.statistic = statistic;
            result.outcome = outcome;
            result.evaluable = evaluable;
            result.reason = reason;
            result.blockRelativeSD = est.diagnostics.blockSD ./ abs(values);
            result.criticalValue = crit;
        end

        function plan = sizeFromPilot(pilot, targetRelativeSE, budgetBlocks, varargin)
            % SIZEFROMPILOT  Blocks needed at one parameter set, from a pilot
            % run, and whether that is within a budget.
            %
            %   plan = PsyRATGamma1516Definitions.sizeFromPilot( ...
            %       pilot, targetRelativeSE, budgetBlocks)
            %   plan = PsyRATGamma1516Definitions.sizeFromPilot( ...
            %       pilot, targetRelativeSE, budgetBlocks, targets)
            %
            %   pilot             an output of universeVariances (or one
            %                     field of the output of componentVariances)
            %   targetRelativeSE  standard error of the mean wanted, as a
            %                     fraction of the target (R4: 0.0015)
            %   budgetBlocks      the largest total number of blocks the
            %                     caller will spend
            %   targets           optional closed-form values to scale by;
            %                     default: the pilot means
            %
            %   For each target the plan holds the total number of blocks
            %   needed
            %     blocksForStandardError  (blockSD/(targetRelativeSE*|target|))^2
            %     blocksForSkewness       (blockSkewness/maxGrandMeanSkewness)^2
            %     blocksForInfluence      (largestBlockZ/maxLargestBlockInfluence)^2,
            %                             a LOWER bound: the largest block of
            %                             a longer run is at least as extreme
            %     blocksNeeded            the largest of the three
            %     withinBudget            blocksNeeded <= budgetBlocks
            %   and, for the run as a whole, blocksNeededAll, withinBudgetAll,
            %   and a one-line message. A heavy-tailed pilot underestimates
            %   its own skewness and SD, so a plan that is within budget is
            %   a forecast, and the outcome of the full run still decides;
            %   a plan that is outside the budget is reported as "not
            %   evaluable at this budget" without running.
            limits = PsyRATGamma1516Definitions.evaluabilityLimits();
            d = pilot.diagnostics;
            if isempty(varargin)
                targets = pilot.mean;
            else
                targets = varargin{1};
            end
            if ~isequal(size(targets), size(pilot.mean))
                error('PsyRATGamma1516Definitions:sizeFromPilot', ...
                    'targets and the pilot estimates must have the same size.');
            end
            plan = struct();
            plan.blocksForStandardError = ceil((d.blockSD ./ (targetRelativeSE * abs(targets))) .^ 2);
            plan.blocksForSkewness = ceil((d.blockSkewness / limits.maxGrandMeanSkewness) .^ 2);
            plan.blocksForInfluence = ceil((d.largestBlockZ / limits.maxLargestBlockInfluence) .^ 2);
            % MATLAB max can omit a NaN when another argument is finite.
            % Check each gate before reducing within or across targets.
            finite = isfinite(plan.blocksForStandardError) & isfinite(plan.blocksForSkewness) & ...
                isfinite(plan.blocksForInfluence);
            plan.requirementsFinite = finite;
            plan.blocksNeeded = NaN(size(finite));
            plan.blocksNeeded(finite) = max(max(plan.blocksForStandardError(finite), plan.blocksForSkewness(finite)), ...
                plan.blocksForInfluence(finite));
            plan.withinBudget = finite & plan.blocksNeeded <= budgetBlocks;
            plan.blocksNeededAll = NaN;
            if all(finite(:))
                plan.blocksNeededAll = max(plan.blocksNeeded(:));
            end
            plan.withinBudgetAll = all(plan.withinBudget(:));
            plan.budgetBlocks = budgetBlocks;
            plan.targetRelativeSE = targetRelativeSE;
            plan.pilotBlocks = d.totalBlocks;
            if any(~finite(:))
                plan.message = 'Not evaluable: the pilot gives no finite block count for at least one target.';
            elseif plan.withinBudgetAll
                plan.message = ['Within budget: about ' num2str(plan.blocksNeededAll) ...
                    ' blocks are forecast, of ' num2str(budgetBlocks) ' allowed.'];
            else
                plan.message = ['Not evaluable at this budget: about ' num2str(plan.blocksNeededAll) ...
                    ' blocks are forecast, and ' num2str(budgetBlocks) ' are allowed.'];
            end
        end

        function counts = participantTrialCounts(cellCounts)
            % PARTICIPANTTRIALCOUNTS  The trial count that defines a
            % participant's D-study: for each event, the median of the
            % participant's counts over the occasions attended (R4 section
            % 1.4, owner ruling of 2026-11-16).
            %
            %   cellCounts  2-by-K; row e = counts of event e; 0 = not attended
            %
            %   This is a second, separate statement of the ruling (sort and
            %   take the middle), so that the oracle's count rule is checked
            %   against it and not against itself. The simulation needs whole
            %   numbers of trials, so a median that falls between two counts
            %   is refused here: such a participant has no exact finite
            %   measurement procedure (derivation section 1) and cannot be
            %   checked by simulation.
            counts = zeros(1, 2);
            for e = 1:2
                row = sort(cellCounts(e, cellCounts(e, :) > 0));
                k = numel(row);
                if k == 0
                    error('PsyRATGamma1516Definitions:cellCounts', ...
                        'The participant attended no occasion for one event.');
                end
                if mod(k, 2) == 1
                    counts(e) = row((k + 1) / 2);
                else
                    below = row(k / 2);
                    above = row(k / 2 + 1);
                    if below ~= above
                        error('PsyRATGamma1516Definitions:fractionalMedian', ...
                            'The median trial count is not a whole number.');
                    end
                    counts(e) = below;
                end
            end
        end

        function crit = criticalValue(familyLevel, comparisons, replicates)
            % CRITICALVALUE  Two-sided critical value, in standard errors,
            % for one comparison among several (Bonferroni).
            %
            %   The statistic (oracle - mean of the replicate means)/SE has a
            %   t distribution with replicates - 1 degrees of freedom when the
            %   replicate means are normal. Each comparison is tested at the
            %   two-sided level familyLevel/comparisons, which bounds the
            %   probability of any false rejection in the family by
            %   familyLevel. R4 uses familyLevel 0.001, 100 comparisons and
            %   40 replicates, which gives 5.0712.
            %
            %   The two-sided tail probability of t with nu degrees of
            %   freedom beyond c is the regularized incomplete beta function
            %   I_x(nu/2, 1/2) at x = nu/(nu + c^2).
            nu = replicates - 1;
            level = familyLevel / comparisons;
            tailLog = @(c) log(betainc(nu ./ (nu + c .^ 2), nu / 2, 0.5)) - log(level);
            crit = fzero(tailLog, [1e-3, 100]);
        end

        function p = detectionProbability(relativeError, relativeSE, replicates, crit)
            % DETECTIONPROBABILITY  Probability that a planted relative error
            % in the oracle is rejected.
            %
            %   relativeError  the planted error as a fraction of the target
            %                  (0.01 for an error variance that is 1 percent
            %                  too large)
            %   relativeSE     the true standard error of the mean of the
            %                  replicates, as a fraction of the target
            %   replicates     number of replicates (R4: 40)
            %   crit           critical value in estimated standard errors
            %
            %   With normal replicate means, the statistic is
            %   T = (Z + delta)/sqrt(W/nu), delta = relativeError/relativeSE,
            %   Z standard normal, W chi-square with nu = replicates - 1
            %   degrees of freedom, independent (a noncentral t). Then
            %     P(|T| > crit) = E_W[ Phi(delta - crit*sqrt(W/nu))
            %                          + Phi(-delta - crit*sqrt(W/nu)) ],
            %   which is integrated numerically over the chi-square density.
            nu = replicates - 1;
            delta = relativeError / relativeSE;
            Phi = @(x) 0.5 * erfc(-x / sqrt(2));
            logDensity = @(w) (nu / 2 - 1) .* log(w) - w / 2 ...
                - (nu / 2) * log(2) - gammaln(nu / 2);
            integrand = @(w) exp(logDensity(w)) .* ...
                (Phi(delta - crit * sqrt(w / nu)) + Phi(-delta - crit * sqrt(w / nu)));
            p = integral(integrand, 0, Inf, 'RelTol', 1e-10, 'AbsTol', 1e-13);
        end

        function n = blocksForStandardError(blockRelativeSD, relativeSE, replicates)
            % BLOCKSFORSTANDARDERROR  Blocks per replicate needed so that the
            % standard error of the mean of the replicates is relativeSE
            % (as a fraction of the target), given the standard deviation of
            % one block estimate as a fraction of the target.
            %
            %   SE of the mean of all blocks = blockSD/sqrt(total blocks), so
            %   total blocks = (blockRelativeSD/relativeSE)^2.
            n = ceil((blockRelativeSD / relativeSE) ^ 2 / replicates);
        end

        function g = gammaDraws(stream, shape)
            % GAMMADRAWS  Gamma(shape, 1) variates from an explicit stream.
            %
            %   Marsaglia and Tsang (2000), "A simple method for generating
            %   gamma variables", ACM Transactions on Mathematical Software,
            %   26(3), 363-372. For shape a >= 1, with d = a - 1/3 and
            %   c = 1/sqrt(9*d): draw x standard normal and u uniform, set
            %   v = (1 + c*x)^3, and accept d*v when v > 0 and
            %   log(u) < x^2/2 + d - d*v + d*log(v). For a < 1, a draw with
            %   shape a + 1 is multiplied by u^(1/a) with a fresh uniform u.
            %   The method is exact. The test file checks this implementation
            %   against the Gamma distribution function.
            sz = size(shape);
            a = shape(:);
            if any(~(a > 0)) || any(~isfinite(a))
                error('PsyRATGamma1516Definitions:shape', ...
                    'Gamma shapes must be positive and finite.');
            end
            small = a < 1;
            boosted = a + double(small);
            d = boosted - 1 / 3;
            c = 1 ./ sqrt(9 * d);
            g = zeros(numel(a), 1);
            todo = reshape(1:numel(a), [], 1);
            while ~isempty(todo)
                x = randn(stream, numel(todo), 1);
                u = rand(stream, numel(todo), 1);
                dd = d(todo);
                v = (1 + c(todo) .* x) .^ 3;
                positive = v > 0;
                % log of a nonpositive v is never used: those draws are
                % rejected by the first condition.
                logV = log(max(v, realmin));
                accept = positive & (log(u) < 0.5 * x .^ 2 + dd - dd .* v + dd .* logV);
                g(todo(accept)) = dd(accept) .* v(accept);
                todo = todo(~accept);
            end
            if any(small)
                u = rand(stream, nnz(small), 1);
                g(small) = g(small) .* u .^ (1 ./ a(small));
            end
            g = reshape(g, sz);
        end

    end
end

% =========================================================================
% Local functions
% =========================================================================

function model = localModel(params, z, scaleEffect)
% LOCALMODEL  Linear predictors and sampling factors at one profile.
z = reshape(z, 1, []);
if numel(z) == 1
    terms = z;
elseif numel(z) == 2
    % Two moderators enter with their product (derivation section 1).
    terms = [z(1), z(2), z(1) * z(2)];
else
    error('PsyRATGamma1516Definitions:moderators', ...
        'One or two moderator values are required.');
end
bdim = reshape(params.b_dim, 1, []);
sdim = reshape(params.b_sigma_dim, 1, []);
if numel(bdim) ~= 2 * numel(terms) || numel(sdim) ~= 2 * numel(terms)
    error('PsyRATGamma1516Definitions:slopes', ...
        'Slope vectors must hold two entries per moderator term.');
end
model = struct();
model.alpha = zeros(1, 2);
model.logSigma = zeros(1, 2);
for e = 1:2
    % The Stan program interleaves slopes by event: the slopes of event e
    % are elements e, e + 2, e + 4, ...
    model.alpha(e) = params.b(e) + sum(bdim(e:2:end) .* terms);
    model.logSigma(e) = params.b_sigma(e) + sum(sdim(e:2:end) .* terms);
end
% Person block: (U_P1, U_P2, W_1, W_2) with covariance diag(sd)*cor*diag(sd).
sdPerson = reshape(params.sd_id, 1, []);
covPerson = (transpose(sdPerson) * sdPerson) .* params.cor_id;
model.personFactor = localFactor(covPerson);
% Five facet blocks: one pair of effects per level.
model.factorO = localPairFactor(params.sd_occ, params.cor_o);
model.factorT = localPairFactor(params.sd_trl, params.cor_t);
model.factorPO = localPairFactor(params.sd_oid, params.cor_po);
model.factorPT = localPairFactor(params.sd_tid, params.cor_pt);
model.factorOT = localPairFactor(params.sd_to, params.cor_ot);
if ischar(scaleEffect) || isstring(scaleEffect)
    if ~strcmp(char(scaleEffect), 'population')
        error('PsyRATGamma1516Definitions:scaleEffect', ...
            'ScaleEffect must be population or two numbers.');
    end
    model.fixedScaleEffect = [];
else
    w = reshape(double(scaleEffect), 1, []);
    if numel(w) ~= 2 || any(~isfinite(w))
        error('PsyRATGamma1516Definitions:scaleEffect', ...
            'ScaleEffect must be population or two finite numbers.');
    end
    model.fixedScaleEffect = w;
end
end

function F = localFactor(S)
% LOCALFACTOR  A matrix F with F*F' = S for a covariance matrix S. The
% Cholesky factor is used when S is positive definite. A singular S (an SD of
% zero, or a correlation of one) uses the symmetric eigenvalue factor.
S = (S + transpose(S)) / 2;
[F, flag] = chol(S, 'lower');
if flag ~= 0
    [V, E] = eig(S);
    F = V * diag(sqrt(max(diag(E), 0)));
end
end

function L = localPairFactor(sd, rho)
% LOCALPAIRFACTOR  Lower factor of [s1^2, rho*s1*s2; rho*s1*s2, s2^2]:
% effect 1 = s1*z1, effect 2 = rho*s2*z1 + s2*sqrt(1 - rho^2)*z2.
sd = reshape(sd, 1, []);
L = [sd(1), 0; rho * sd(2), sd(2) * sqrt(max(0, 1 - rho ^ 2))];
end

function pair = localPairs(stream, L, sz)
% LOCALPAIRS  Arrays of size sz holding the event-1 and event-2 effects of
% one block: pair{1} and pair{2}, correlated through the factor L.
z1 = randn(stream, sz);
z2 = randn(stream, sz);
pair = {L(1, 1) * z1, L(2, 1) * z1 + L(2, 2) * z2};
end

function eff = localPersonEffects(stream, model, sz)
% LOCALPERSONEFFECTS  eff{1}, eff{2}: location effects of events 1 and 2;
% eff{3}, eff{4}: log-SD effects. Each has size sz. When the log-SD effects
% are fixed (typical person, or a participant), the location effects are
% still population draws: the first two rows of the factor are used as they
% are, so their marginal distribution is unchanged.
z = cell(1, 4);
for j = 1:4
    z{j} = randn(stream, sz);
end
eff = cell(1, 4);
for k = 1:4
    acc = zeros(sz);
    for j = 1:4
        if model.personFactor(k, j) ~= 0
            acc = acc + model.personFactor(k, j) * z{j};
        end
    end
    eff{k} = acc;
end
if ~isempty(model.fixedScaleEffect)
    eff{3} = model.fixedScaleEffect(1) * ones(sz);
    eff{4} = model.fixedScaleEffect(2) * ones(sz);
end
end

function X = localSimulateScores(stream, model, design, nb)
% LOCALSIMULATESCORES  Observed difference scores of nb blocks.
%
% Output X has size nb-by-J-by-2: block, person, condition set (a or b).
% Array dimensions used inside: (block, person, condition set, occasion,
% trial level). An effect that does not depend on a dimension has size one
% there and is expanded implicitly.
%
% Sharing between the two condition sets of a block:
%   occasions fixed  one set of occasion effects and of person-by-occasion
%                    effects serves both condition sets (size one in the
%                    condition dimension); otherwise two independent sets
%   trials fixed     likewise for trial and person-by-trial effects
%   occasion-by-trial effects are always independent between the two
%                    condition sets, because at least one of the two facets
%                    has new conditions (two fixed facets are not a
%                    universe considered here)
% Persons within a block share the occasion, trial, and occasion-by-trial
% effects of each condition set (a crossed design), and nothing else.
J = design.persons;
nocc = design.nocc;
n = design.ntrials;
nmax = max(n);
setsO = 2 - double(design.fixedOccasions);
setsT = 2 - double(design.fixedTrials);

person = localPersonEffects(stream, model, [nb, J]);
occ = localPairs(stream, model.factorO, [nb, 1, setsO, nocc, 1]);
trl = localPairs(stream, model.factorT, [nb, 1, setsT, 1, nmax]);
po = localPairs(stream, model.factorPO, [nb, J, setsO, nocc, 1]);
pt = localPairs(stream, model.factorPT, [nb, J, setsT, 1, nmax]);
ot = localPairs(stream, model.factorOT, [nb, 1, 2, nocc, nmax]);

X = zeros(nb, J, 2);
signs = [1, -1];
for e = 1:2
    ne = n(e);
    % Event e uses the first n_e trial levels of the common ordered trial
    % universe (derivation section 1), so the two events share
    % min(n_1, n_2) levels of U_T, U_PT, and U_OT.
    logMu = model.alpha(e) + person{e} + occ{e} + trl{e}(:, :, :, :, 1:ne) ...
        + po{e} + pt{e}(:, :, :, :, 1:ne) + ot{e}(:, :, :, :, 1:ne);
    mu = exp(logMu);                                   % nb, J, 2, nocc, ne
    sigma = exp(model.logSigma(e) + person{2 + e});    % nb, J
    % Gamma with mean mu and variance sigma^2: shape (mu/sigma)^2 and scale
    % sigma^2/mu (the reciprocal of the rate mu/sigma^2).
    y = PsyRATGamma1516Definitions.gammaDraws(stream, (mu ./ sigma) .^ 2) ...
        .* (sigma .^ 2 ./ mu);
    X = X + signs(e) * mean(mean(y, 5), 4);
end
end

function moments = localAccumulate(moments, block)
% LOCALACCUMULATE  Running sums for the mean and the second, third, and
% fourth central moments of the block estimates (one column per target),
% and the smallest and largest block.
%
% Powers are taken of (block - shift), with shift fixed at the column means
% of the first batch. Sums of raw powers of numbers far from zero would
% lose digits in the central moments; after the shift the mean of the
% summands is close to zero.
if isempty(moments)
    T = size(block, 2);
    moments = struct('n', 0, 'shift', mean(block, 1), 's1', zeros(1, T), ...
        's2', zeros(1, T), 's3', zeros(1, T), 's4', zeros(1, T), ...
        'smallest', inf(1, T), 'largest', -inf(1, T));
end
y = block - moments.shift;
moments.n = moments.n + size(block, 1);
moments.s1 = moments.s1 + sum(y, 1);
moments.s2 = moments.s2 + sum(y .^ 2, 1);
moments.s3 = moments.s3 + sum(y .^ 3, 1);
moments.s4 = moments.s4 + sum(y .^ 4, 1);
moments.smallest = min(moments.smallest, min(block, [], 1));
moments.largest = max(moments.largest, max(block, [], 1));
end

function d = localDiagnostics(moments)
% LOCALDIAGNOSTICS  Per-target diagnostics of the block estimates from the
% running sums (see EVALUABILITY in the class header).
n = moments.n;
a = moments.s1 / n;                               % mean of (block - shift)
m2 = moments.s2 / n - a .^ 2;
m3 = moments.s3 / n - 3 * a .* moments.s2 / n + 2 * a .^ 3;
m4 = moments.s4 / n - 4 * a .* moments.s3 / n + 6 * a .^ 2 .* moments.s2 / n - 3 * a .^ 4;
m2(~isfinite(m2)) = NaN;
m2(m2 < 0) = 0;
center = moments.shift + a;
d = struct();
d.totalBlocks = n;
d.blockMean = center;
d.blockSD = sqrt(m2 * n / (n - 1));
d.blockRelativeSD = d.blockSD ./ abs(center);
d.blockSkewness = m3 ./ m2 .^ 1.5;
d.blockExcessKurtosis = m4 ./ m2 .^ 2 - 3;
d.largestBlockZ = max(moments.largest - center, center - moments.smallest) ./ d.blockSD;
% Blocks that are all equal have no spread: the standardized quantities are
% defined as zero there, and the standard error is zero as well.
flat = m2 == 0;
d.blockSkewness(flat) = 0;
d.blockExcessKurtosis(flat) = 0;
d.largestBlockZ(flat) = 0;
d.grandMeanSkewness = d.blockSkewness / sqrt(n);
d.largestBlockInfluence = d.largestBlockZ / sqrt(n);
end

function [evaluable, reason] = localEvaluable(se, diagnostics, limits)
% LOCALEVALUABLE  Whether each target's run supports the t reference.
evaluable = true(size(se));
reason = repmat({''}, size(se));
for k = 1:numel(se)
    if ~isfinite(se(k))
        evaluable(k) = false;
        reason{k} = 'the standard error is not finite';
    elseif ~isfinite(diagnostics.grandMeanSkewness(k)) || ~isfinite(diagnostics.largestBlockInfluence(k))
        evaluable(k) = false;
        reason{k} = 'the grand-mean skewness or largest-block influence is nonfinite';
    elseif abs(diagnostics.grandMeanSkewness(k)) > limits.maxGrandMeanSkewness
        evaluable(k) = false;
        reason{k} = ['the skewness of the grand mean, ' num2str(diagnostics.grandMeanSkewness(k), 3) ...
            ', exceeds the limit ' num2str(limits.maxGrandMeanSkewness) ...
            ' (block skewness ' num2str(diagnostics.blockSkewness(k), 4) ...
            ' over ' num2str(diagnostics.totalBlocks) ' blocks)'];
    elseif diagnostics.largestBlockInfluence(k) > limits.maxLargestBlockInfluence
        evaluable(k) = false;
        reason{k} = ['the largest block moves the mean by ' ...
            num2str(diagnostics.largestBlockInfluence(k), 3) ' standard errors, above the limit ' ...
            num2str(limits.maxLargestBlockInfluence) ' (' num2str(diagnostics.largestBlockZ(k), 4) ...
            ' block SDs from the mean)'];
    end
end
end

function field = localPack(m, s, reps, diagnostics, evaluable, reason, columns, shape)
% LOCALPACK  One group of component targets as a struct. shape is the size
% the columns are reshaped to before a final transpose when it has two rows
% of components ([7 2] gives a 2-by-7 array, events by components).
arrange = @(x) localArrange(x(columns), shape);
field = struct();
field.mean = arrange(m);
field.se = arrange(s);
field.replicates = reps(:, columns);
names = {'blockMean', 'blockSD', 'blockRelativeSD', 'blockSkewness', 'blockExcessKurtosis', ...
    'largestBlockZ', 'grandMeanSkewness', 'largestBlockInfluence'};
field.diagnostics = struct('totalBlocks', diagnostics.totalBlocks);
for k = 1:numel(names)
    field.diagnostics.(names{k}) = arrange(diagnostics.(names{k}));
end
field.evaluable = arrange(evaluable);
field.reason = arrange(reason);
end

function y = localArrange(x, shape)
% Columns in storage order to the reported shape: [1 n] stays a row; [7 2]
% becomes 2-by-7 (first seven columns are the first row).
if shape(1) == 1
    y = reshape(x, 1, []);
else
    y = transpose(reshape(x, shape));
end
end

function block = localBlockEstimates(X)
% LOCALBLOCKESTIMATES  Unbiased block estimates [universe, relative,
% absolute] from scores X (block, person, condition set). See the class
% header for the derivation.
J = size(X, 2);
a = X(:, :, 1);
b = X(:, :, 2);
d = a - b;
absolute = mean(d .^ 2, 2) / 2;
relative = var(d, 0, 2) / 2;
ac = a - mean(a, 2);
bc = b - mean(b, 2);
universe = sum(ac .* bc, 2) / (J - 1);
block = [universe, relative, absolute];
end

function block = localSimulateComponents(stream, model, nb)
% LOCALSIMULATECOMPONENTS  Block estimates of the components (nb-by-30).
%
% Array dimensions: (block, person, occasion, trial level), two levels of
% each facet. mu{e} is the conditional mean of event e at the eight cells.
person = localPersonEffects(stream, model, [nb, 2]);
occ = localPairs(stream, model.factorO, [nb, 1, 2, 1]);
trl = localPairs(stream, model.factorT, [nb, 1, 1, 2]);
po = localPairs(stream, model.factorPO, [nb, 2, 2, 1]);
pt = localPairs(stream, model.factorPT, [nb, 2, 1, 2]);
ot = localPairs(stream, model.factorOT, [nb, 1, 2, 2]);
mu = cell(1, 2);
for e = 1:2
    mu{e} = exp(model.alpha(e) + person{e} + occ{e} + trl{e} ...
        + po{e} + pt{e} + ot{e});                      % nb, 2, 2, 2
end

% Facets in each of the seven supports: columns person, occasion, trial.
supports = logical([1 0 0; 0 1 0; 0 0 1; 1 1 0; 1 0 1; 0 1 1; 1 1 1]);
block = zeros(nb, 30);
for s = 1:7
    in = supports(s, :);
    L1 = localContrast(mu{1}, in, nb);
    L2 = localContrast(mu{2}, in, nb);
    scale = 2 ^ nnz(in);
    k11 = localPairProduct(L1, L1) / scale;      % event 1 component
    k22 = localPairProduct(L2, L2) / scale;      % event 2 component
    k12 = localPairProduct(L1, L2) / scale;      % cross-event covariance
    block(:, s) = k11;
    block(:, 7 + s) = k22;
    block(:, 14 + s) = k12;
    % Component of mu_1 - mu_2: its contrast is L1 - L2, and the product of
    % (L1 - L2) at c with (L1 - L2) at c' expands to this combination.
    block(:, 21 + s) = k11 + k22 - 2 * k12;
end

% Observation variance: two independent Gamma draws at one cell of each of
% the two persons (first occasion, first trial level); (Y - Y')^2/2 has
% expectation sigma^2 given the cell. The spread of this estimate comes
% from the persons' sigma, which every cell of a person shares, so more
% cells per person would add draws and little precision.
for e = 1:2
    sigma = exp(model.logSigma(e) + person{2 + e});    % nb, 2
    cellMean = mu{e}(:, :, 1, 1);                      % nb, 2
    shape = (cellMean ./ sigma) .^ 2;
    scaleY = sigma .^ 2 ./ cellMean;
    y1 = PsyRATGamma1516Definitions.gammaDraws(stream, shape) .* scaleY;
    y2 = PsyRATGamma1516Definitions.gammaDraws(stream, shape) .* scaleY;
    block(:, 28 + e) = mean((y1 - y2) .^ 2 / 2, 2);
end
end

function L = localContrast(M, in, nb)
% LOCALCONTRAST  First differences of M (block, person, occasion, trial)
% over every facet flagged in the logical vector in. The result is reshaped
% to nb-by-K, one column per level combination of the facets not in the
% support (K = 1, 2, or 4). With K = 4 the columns are, in order, the
% combinations (1,1), (2,1), (1,2), (2,2) of the two remaining facets, so
% columns 1 and 4 are complementary, and so are columns 2 and 3. With K = 2
% the two columns are complementary.
L = M;
for facet = 1:3
    if in(facet)
        L = diff(L, 1, facet + 1);
    end
end
L = reshape(L, nb, []);
end

function p = localPairProduct(A, B)
% LOCALPAIRPRODUCT  Mean over complementary level combinations of the
% product of contrast A at one combination and contrast B at the
% complementary one, symmetrized in A and B.
K = size(A, 2);
switch K
    case 1
        % The support holds all three facets: no remaining level. The
        % contrast uses all eight cells and its square (or product across
        % events) is the estimate.
        p = A .* B;
    case 2
        p = (A(:, 1) .* B(:, 2) + A(:, 2) .* B(:, 1)) / 2;
    case 4
        p = (A(:, 1) .* B(:, 4) + A(:, 4) .* B(:, 1) ...
            + A(:, 2) .* B(:, 3) + A(:, 3) .* B(:, 2)) / 4;
    otherwise
        error('PsyRATGamma1516Definitions:contrast', ...
            'Unexpected number of level combinations.');
end
end

function opts = localOptions(args, names, defaults)
% LOCALOPTIONS  Minimal name-value parser (exact, case-sensitive names).
opts = struct();
for k = 1:numel(names)
    opts.(names{k}) = defaults{k};
end
if mod(numel(args), 2) ~= 0
    error('PsyRATGamma1516Definitions:options', 'Options must be name-value pairs.');
end
for k = 1:2:numel(args)
    name = args{k};
    if ~(ischar(name) || isstring(name)) || ~any(strcmp(char(name), names))
        error('PsyRATGamma1516Definitions:options', 'Unknown option name.');
    end
    opts.(char(name)) = args{k + 1};
end
end

function localRequireSeed(seed)
if isempty(seed) || ~isscalar(seed) || ~isnumeric(seed) || seed < 0 || seed ~= fix(seed)
    error('PsyRATGamma1516Definitions:seed', ...
        'A nonnegative whole-number Seed is required.');
end
end

function localRequireWhole(value, count, name)
value = reshape(value, 1, []);
if numel(value) ~= count || any(~isfinite(value)) || any(value < 1) || any(value ~= fix(value))
    error('PsyRATGamma1516Definitions:design', ...
        [name ' must hold ' num2str(count) ' positive whole number(s).']);
end
end
