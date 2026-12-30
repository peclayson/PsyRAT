classdef PsyRATGamma1516Prior
    % Sampler and log density of the JOINT PRIOR of the Gamma location-scale
    % two-occasion dynamic models (analyses 15 and 16), for validation only.
    %
    % Why this exists. Simulation-based calibration (ruling R4, Draft 7,
    % section 5) draws every parameter from the joint prior, simulates a
    % dataset, fits it, and ranks the generating values among the posterior
    % draws. That needs a sampler for the joint prior that is written apart
    % from production and is itself checked (Draft 7, section 3 item 10 and
    % section 4, check A4) before any validation fit is trusted.
    %
    % Independence. Nothing in this file calls a psyrat_* production function.
    % The shipped constants are restated here as literals, each with the line
    % of the Stan program that states it, and the tests tie them to
    % production (tests/TestGamma1516Prior.m): to the text of that program and
    % of the golden program made from it, to psyrat_default_priors, and to the
    % density reference of check A1 (PsyRATGammaDifftrtDensityReference).
    %
    % ------------------------------------------------------------------------
    % The model whose prior this is
    % ------------------------------------------------------------------------
    % The program: tests/fixtures/gamma_trt/dynrel_gamma_ls_diff_trt_onefacet.stan.
    % It is the plain program that the builder of analyses 15 and 16 writes,
    % and it states every prior once. The stage psyrat_gamma_trt_cellcoord
    % rewrites it in other coordinates of the same model. The result is the
    % golden program that is fitted, the same text for both analyses. For
    % event e, participant p, occasion o, and trial t,
    %
    %   log mu    = b[e] + x_p' * b_dim[., e] + person[p, e] + occasion[o, e]
    %             + trial[t, e] + personOccasion[p, o, e] + personTrial[p, t, e]
    %             + trialOccasion[t, o, e]
    %   log sigma = b_sigma[e] + x_p' * b_sigma_dim[., e] + person[p, e + 2]
    %   score     ~ Gamma(shape = (mu / sigma)^2, rate = mu / sigma^2)
    %
    % so that the conditional mean of a score is mu and its conditional SD is
    % sigma (lines 88 to 91 and 126). The person block has four
    % columns (two log means, two log residual SDs); the five other blocks have
    % two (one per event). Each block is multivariate normal with covariance
    % diag(sd) * correlation * diag(sd).
    %
    % ------------------------------------------------------------------------
    % Every hyperparameter with a prior (shipped values)
    % ------------------------------------------------------------------------
    % "Line" is the line of the program named above. KDIM is 2 with one
    % moderator and 6 with two moderators and their product.
    %
    %   Stan name            Dim     Prior                               Line
    %   -------------------  ------  ----------------------------------  -------------
    %   b                    2       normal(mu_prior_center[e], 0.5)     99
    %   b_sigma              2       normal(log_sigma_prior_center[e],   100
    %                                0.5)
    %   b_dim                KDIM    normal(0, 0.5)                      116
    %   b_sigma_dim          KDIM    normal(0, 0.25)                     117
    %   sd_id[1], sd_id[2]   2       half-t(3, 0, 0.35) * exp(-sd^4)     101, 102, 118
    %   sd_id[3], sd_id[4]   2       half-t(3, 0, 0.5)  * exp(-sd^4)     103, 104, 118
    %   L_id   (cor_id)      4 x 4   LKJ(1)                              105
    %   sd_trl               2       half-t(3, 0, 0.35) * exp(-sd^4)     106, 119
    %   L_trl  (cor_t)       2 x 2   LKJ(1)                              107
    %   sd_occ               2       half-normal(0, 0.15) * exp(-sd^4)   108, 120
    %   L_occ  (cor_o)       2 x 2   LKJ(1)                              109
    %   sd_tid               2       half-t(3, 0, 0.35) * exp(-sd^4)     110, 121
    %   L_tid  (cor_pt)      2 x 2   LKJ(1)                              111
    %   sd_oid               2       half-t(3, 0, 0.35) * exp(-sd^4)     112, 122
    %   L_oid  (cor_po)      2 x 2   LKJ(1)                              113
    %   sd_to                2       half-t(3, 0, 0.35) * exp(-sd^4)     114, 123
    %   L_to   (cor_ot)      2 x 2   LKJ(1)                              115
    %
    % That is 14 SDs, 11 correlations (6 in the person block, 1 in each of the
    % five others), 4 intercepts, and 4 moderator coefficients per moderator
    % term: 33 quantities with one moderator and 41 with two and their product
    % (Draft 7, lines 400 to 401). hyperparameterTable() returns the same
    % table as data, and a test compares every cited line with the program text.
    %
    % Three points about how the fitted program states these priors:
    %   1. The program named above has the coefficients and effects as
    %      parameters. The fitted program samples other coordinates of the same
    %      quantities, and computes or draws the coefficients from them. Their
    %      joint prior is the same
    %      (tests/fixtures/gamma_trt/check_equivalence.py). The plain form is
    %      also how the dense reference of check A1 states the model.
    %   2. The fitted program samples sd_*_unit and sets
    %      sd_* = constant * sd_*_unit. The constant is a start scale that enters
    %      no prior, and a constant factor has a constant Jacobian, so the
    %      prior density of sd_* is the one stated in the table.
    %   3. "exp(-sd^4)" is the quartic tail factor exp(-(sd / c)^4) with the
    %      tail constant c = 1 (lines 118 to 123). The factor multiplies
    %      the half-t or half-normal core, so the SD prior is proportional to
    %      core(sd) * exp(-(sd / c)^4) on sd > 0.
    % The intercept prior centers are data of the program (lines 15 and
    % 16). Production derives them from the scores (ruling R2). Calibration
    % needs a prior that does not depend on the data, so this class takes them
    % as fixed constants: see fixedCenters().
    %
    % ------------------------------------------------------------------------
    % Sampling methods (all exact; no approximation is involved)
    % ------------------------------------------------------------------------
    %   normal        mean + sd * randn(stream).
    %   half-t(3)     scale * |z1| / sqrt((z2^2 + z3^2 + z4^2) / 3) with four
    %                 independent standard normal draws: the definition of a
    %                 Student t variate with 3 degrees of freedom.
    %   half-normal   scale * |z|.
    %   quartic tail  rejection from the core. The factor exp(-(sd / c)^4) is
    %                 at most 1, so a draw from the core that is accepted with
    %                 probability exp(-(sd / c)^4) has density proportional to
    %                 core * factor.
    %   LKJ           the C-vine construction of Lewandowski, Kurowicka, and Joe
    %                 (2009), written in Cholesky form: for a K x K matrix with
    %                 shape eta, the partial correlation of variables j and i
    %                 given variables 1 to j - 1 (j < i) is drawn as
    %                 2 * Beta(beta_j, beta_j) - 1 with
    %                 beta_j = eta + (K - 1 - j) / 2, independently, and row i
    %                 of the Cholesky factor is built from those partial
    %                 correlations. This is the route that Stan's
    %                 lkj_corr_cholesky_rng takes.
    %   Beta, Gamma   Beta(a, a) is G1 / (G1 + G2) with two independent
    %                 Gamma(a, 1) draws. Gamma draws use the method of
    %                 Marsaglia and Tsang (2000): an exact rejection sampler
    %                 that needs only normal and uniform draws, which is what a
    %                 RandStream object provides. (The Statistics and Machine
    %                 Learning Toolbox functions randg and gamrnd draw from the
    %                 global stream and take no stream argument, so they cannot
    %                 be used here.)
    %
    % Reproducibility. Every random number comes from the RandStream object
    % the caller passes in. The global stream is never read or changed. The
    % order of the draws is fixed (coefficients, then SDs by block, then
    % correlation matrices by block) and documented in drawMany.
    %
    % MATLAB functions used: base MATLAB only (RandStream, randn, rand,
    % gammaln, integral, fzero, chol). No Statistics and Machine Learning
    % Toolbox function is called.
    %
    % References (titles, authors, years, venues, and DOIs retrieved
    % 2026-11-19; volumes and pages were not returned and are left out).
    %   Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
    %     correlation matrices based on vines and extended onion method.
    %     Journal of Multivariate Analysis. doi:10.1016/j.jmva.2009.04.008
    %   Marsaglia, G., & Tsang, W. W. (2000). A simple method for generating
    %     gamma variables. ACM Transactions on Mathematical Software.
    %     doi:10.1145/358407.358414

    methods (Static)

        %==================================================================
        % Prior configurations
        %==================================================================
        function centers = fixedCenters()
            % Fixed intercept prior centers for calibration: two log means,
            % then two log residual SDs.
            %
            % Source. Draft 7, lines 259 to 261, calls for "the constants
            % production used before ruling R2". Before that ruling the
            % program text carried the literals 1.70475 and 0.606136, which
            % are log(5.5) and log(5.5) + 0.5 * log(2 / 18) printed with six
            % significant digits (EVIDENCE_MEMO_R1_R3.md, lines 131 to 134;
            % PsyRATGammaDifftrtDensityReference.stageFivePrior, line 133).
            % The literals are used here, not the unrounded logarithms,
            % because the literals are what the fitted program contained.
            % Both events share one center per submodel.
            centers = [1.70475 1.70475 0.606136 0.606136];
        end

        function spec = shippedSpec()
            % The shipped priors of analyses 15 and 16 with fixed centers.
            % Every number is restated from the Stan program that the class
            % header names (line numbers there). A test compares this struct with
            % specFromPriors(psyrat_default_priors(), fixedCenters()).
            %
            % Fields (the layout matches the prior struct of the density
            % reference, so that one struct can describe both):
            %   center        1 x 4  intercept prior means (2 log means, 2 log SDs)
            %   intercept_sd  1 x 4  intercept prior SDs, same order
            %   slope_sd      1 x 4  moderator coefficient prior SDs by column
            %                        (log mean event 1 and 2, log SD event 1 and 2)
            %   lkj           shape of the LKJ prior of every correlation matrix
            %   tail          tail constant c of the factor exp(-(sd / c)^4)
            %   sd.<block>    family ('halft3' or 'halfnormal') and scale per
            %                 element, for the blocks id (4 SDs), trl, occ,
            %                 tid, oid, and to (2 SDs each)
            spec = struct( ...
                'name', 'shipped', ...
                'center', PsyRATGamma1516Prior.fixedCenters(), ...
                'intercept_sd', [0.5 0.5 0.5 0.5], ...       % lines 99 and 100
                'slope_sd', [0.5 0.5 0.25 0.25], ...         % lines 116 and 117
                'lkj', 1, ...                                % lines 105, 107, 109, 111, 113, 115
                'tail', 1, ...                               % lines 118 to 123
                'sd', struct( ...
                    'id',  struct('family', 'halft3', 'scale', [0.35 0.35 0.5 0.5]), ...   % lines 101 to 104
                    'trl', struct('family', 'halft3', 'scale', [0.35 0.35]), ...           % line 106
                    'occ', struct('family', 'halfnormal', 'scale', [0.15 0.15]), ...       % line 108 (ruling R1)
                    'tid', struct('family', 'halft3', 'scale', [0.35 0.35]), ...           % line 110
                    'oid', struct('family', 'halft3', 'scale', [0.35 0.35]), ...           % line 112
                    'to',  struct('family', 'halft3', 'scale', [0.35 0.35])));             % line 114
        end

        function spec = realisticSpec()
            % The realistic-region priors of Draft 7, section 5 (lines 347 to
            % 352): the shipped priors with narrower scales. Arms S2, S3, and
            % S4 and stage D1 draw their parameters from this configuration.
            %
            %   intercept SDs                         0.25   (shipped 0.5)
            %   moderator coefficients, log mean      0.25   (shipped 0.5)
            %   moderator coefficients, log SD        0.125  (shipped 0.25)
            %   person log-mean SD scale              0.25   (shipped 0.35)
            %   person log-residual-SD SD scale       0.3    (shipped 0.5)
            %   trial, person-by-trial, and
            %     person-by-occasion SD scales        0.15   (shipped 0.35)
            %   trial-by-occasion SD scale            0.10   (shipped 0.35)
            %   occasion SDs, LKJ shape, tail         as shipped
            %
            % The draft states that these scales are its author's judgment of
            % a realistic range and are not estimated from data (lines 352 to
            % 355). The centers are the fixed centers.
            spec = PsyRATGamma1516Prior.shippedSpec();
            spec.name = 'realistic';
            spec.intercept_sd = [0.25 0.25 0.25 0.25];          % Draft 7, line 348
            spec.slope_sd = [0.25 0.25 0.125 0.125];            % Draft 7, lines 348 to 349
            spec.sd.id.scale = [0.25 0.25 0.3 0.3];             % Draft 7, lines 349 to 350
            spec.sd.trl.scale = [0.15 0.15];                    % Draft 7, line 351
            spec.sd.tid.scale = [0.15 0.15];                    % Draft 7, line 351
            spec.sd.oid.scale = [0.15 0.15];                    % Draft 7, line 351
            spec.sd.to.scale = [0.10 0.10];                     % Draft 7, lines 351 to 352
            % spec.sd.occ, spec.lkj, and spec.tail stay as shipped (Draft 7, line 352).
        end

        function overrides = realisticPriorOverrides()
            % The realistic-region scales as fields of the toolbox's priors
            % struct, for a caller that fits with these priors ("supplied
            % through the existing prior fields", Draft 7, lines 347 to 348).
            % The mapping from field to Stan statement is the one documented
            % in specFromPriors. Fields that stay as shipped are left out.
            overrides = struct('gamma', struct( ...
                'mu_sd', 0.25, 'sigma_sd', 0.25, ...     % intercept SDs
                'b', 0.25, 'b_sigma', 0.125, ...         % moderator coefficients
                'sig_u', 0.25, 'sig_sd', 0.3, ...        % person log-mean and log-SD scales
                'sig_trl', 0.15, 'sig_trlxid', 0.15, ... % trial, person-by-trial
                'sig_occxid', 0.15, ...                  % person-by-occasion
                'sig_trlxocc', 0.10));                   % trial-by-occasion
        end

        function spec = specFromPriors(priors, centers)
            % Read the prior configuration of analyses 15 and 16 from a
            % toolbox priors struct (the struct that psyrat_default_priors
            % returns, possibly with overrides) and fixed intercept centers.
            %
            % The caller supplies the struct, so this class does not call
            % production. Which field feeds which statement was read from the
            % builder (psyrat_computevarcomp.m; line numbers as of commit
            % ca1eb77 of the branch feature/gamma1516-qualification, and they
            % move whenever that file changes, so find a statement by its text
            % if a number no longer matches):
            %   gamma.mu_sd, gamma.sigma_sd   intercept SDs          lines 17428 to 17429
            %   gamma.sig_u                   sd_id[1], sd_id[2]     lines 17430 to 17431
            %   gamma.sig_sd                  sd_id[3], sd_id[4]     lines 17432 to 17433
            %   gamma.lkj                     every LKJ shape        lines 17434, 17450
            %   gamma.sig_trl                 sd_trl                 lines 17228, 17449
            %   gamma.sig_trlxid              sd_tid                 lines 17230, 17449
            %   gamma.sig_occxid              sd_oid                 lines 17231, 17449
            %   gamma.sig_trlxocc             sd_to                  lines 17232, 17449
            %   gamma.dynamic_trt_occ_sd_family and _scale
            %                                 sd_occ                 line 17489 and
            %                                 psyrat_gamma_difftrt_occ_prior.m
            %   gamma.b, gamma.b_sigma        moderator coefficients lines 17519 to 17520
            %   gamma.dynamic_trt_tail_scale  tail constant          lines 17526 to 17533
            % gamma.sig_occ is NOT read by analyses 15 and 16
            % (psyrat_default_priors.m, lines 300 to 301), and neither are
            % gamma.mu_center and gamma.sigma_center (lines 309 to 310).
            assert(isstruct(priors) && isscalar(priors) && isfield(priors, 'gamma'), ...
                'PsyRATGamma1516Prior:priors', 'A toolbox priors struct with a gamma field is required.');
            gp = priors.gamma;
            needed = {'mu_sd', 'sigma_sd', 'sig_u', 'sig_sd', 'lkj', 'sig_trl', 'sig_trlxid', ...
                'sig_occxid', 'sig_trlxocc', 'dynamic_trt_occ_sd_family', 'dynamic_trt_occ_sd_scale', ...
                'b', 'b_sigma', 'dynamic_trt_tail_scale'};
            for k = 1:numel(needed)
                assert(isfield(gp, needed{k}), 'PsyRATGamma1516Prior:priors', ...
                    'priors.gamma.%s is missing.', needed{k});
            end
            assert(isnumeric(centers) && isreal(centers) && numel(centers) == 4 && all(isfinite(centers(:))), ...
                'PsyRATGamma1516Prior:centers', 'Four finite intercept prior centers are required (2 log means, 2 log SDs).');
            occFamily = lower(char(gp.dynamic_trt_occ_sd_family));
            spec = struct( ...
                'name', 'from priors struct', ...
                'center', reshape(double(centers), 1, 4), ...
                'intercept_sd', [gp.mu_sd gp.mu_sd gp.sigma_sd gp.sigma_sd], ...
                'slope_sd', [gp.b gp.b gp.b_sigma gp.b_sigma], ...
                'lkj', gp.lkj, ...
                'tail', gp.dynamic_trt_tail_scale, ...
                'sd', struct( ...
                    'id',  struct('family', 'halft3', 'scale', [gp.sig_u gp.sig_u gp.sig_sd gp.sig_sd]), ...
                    'trl', struct('family', 'halft3', 'scale', [gp.sig_trl gp.sig_trl]), ...
                    'occ', struct('family', occFamily, 'scale', gp.dynamic_trt_occ_sd_scale * [1 1]), ...
                    'tid', struct('family', 'halft3', 'scale', [gp.sig_trlxid gp.sig_trlxid]), ...
                    'oid', struct('family', 'halft3', 'scale', [gp.sig_occxid gp.sig_occxid]), ...
                    'to',  struct('family', 'halft3', 'scale', [gp.sig_trlxocc gp.sig_trlxocc])));
            PsyRATGamma1516Prior.validateSpec(spec);
        end

        function validateSpec(spec)
            % Refuse a prior configuration that this class cannot sample
            % exactly as stated. Every sampler below assumes these conditions.
            id = 'PsyRATGamma1516Prior:spec';
            assert(isstruct(spec) && isscalar(spec), id, 'The prior configuration must be a scalar struct.');
            for f = {'center', 'intercept_sd', 'slope_sd', 'lkj', 'tail', 'sd'}
                assert(isfield(spec, f{1}), id, 'The prior configuration lacks the field %s.', f{1});
            end
            realVector = @(v, n) isnumeric(v) && isreal(v) && numel(v) == n;
            assert(realVector(spec.center, 4) && all(isfinite(spec.center(:))), id, ...
                'center must hold four finite values.');
            assert(realVector(spec.intercept_sd, 4) && all(isfinite(spec.intercept_sd(:)) & spec.intercept_sd(:) > 0), id, ...
                'intercept_sd must hold four finite positive values.');
            assert(realVector(spec.slope_sd, 4) && all(isfinite(spec.slope_sd(:)) & spec.slope_sd(:) > 0), id, ...
                'slope_sd must hold four finite positive values.');
            assert(realVector(spec.lkj, 1) && isfinite(spec.lkj) && spec.lkj > 0, id, ...
                'lkj must be a finite positive shape.');
            % An infinite tail constant removes the quartic factor. No shipped
            % or realistic configuration uses it; it exists so that a test can
            % show that leaving the factor out is detected.
            assert(realVector(spec.tail, 1) && ~isnan(spec.tail) && spec.tail > 0, id, ...
                'tail must be a positive tail constant (Inf removes the factor).');
            [blocks, dims] = localBlocks();
            assert(isstruct(spec.sd) && isscalar(spec.sd), id, 'sd must be a scalar struct with one field per block.');
            for b = 1:numel(blocks)
                assert(isfield(spec.sd, blocks{b}), id, 'sd lacks the block %s.', blocks{b});
                one = spec.sd.(blocks{b});
                assert(isstruct(one) && isscalar(one) && isfield(one, 'family') && isfield(one, 'scale'), id, ...
                    'sd.%s must have the fields family and scale.', blocks{b});
                assert(ischar(one.family) && any(strcmp(one.family, {'halft3', 'halfnormal'})), id, ...
                    'sd.%s.family must be ''halft3'' or ''halfnormal''.', blocks{b});
                assert(realVector(one.scale, dims(b)) && all(isfinite(one.scale(:)) & one.scale(:) > 0), id, ...
                    'sd.%s.scale must hold %d finite positive values.', blocks{b}, dims(b));
            end
        end

        function rows = hyperparameterTable(spec)
            % The table of the class header as data: one row per group of
            % hyperparameters, with the lines of the plain program that
            % state its prior and the statement expected on each line. The
            % expected statements are printed from SPEC (default:
            % shippedSpec()), in the number format the builder uses, so that
            % a test which compares them with program text ties the constants
            % of this class to the program that production emits: with the
            % shipped configuration, and with the realistic-region
            % configuration against the program that production builds from
            % realisticPriorOverrides(). The plain program has the same lines
            % under every configuration; only the numbers on the prior lines
            % differ. The coordinate stage carries them into the fitted
            % program.
            %
            % Fields of each row:
            %   stan       Stan name(s)
            %   dimension  number of scalar quantities ('KDIM' for the
            %              moderator coefficients, whose number depends on
            %              the number of moderators)
            %   prior      the prior in words
            %   lines      line numbers
            %   text       expected statement on each of those lines
            if nargin < 1, spec = PsyRATGamma1516Prior.shippedSpec(); end
            PsyRATGamma1516Prior.validateSpec(spec);
            s = spec;
            % The program states one scale per two-column block, one scale for
            % each pair of person SDs, and one SD for each pair of
            % coefficients. A configuration that differs within a pair has no
            % program text and is refused here.
            pairsEqual = s.intercept_sd(1) == s.intercept_sd(2) && s.intercept_sd(3) == s.intercept_sd(4) && ...
                s.slope_sd(1) == s.slope_sd(2) && s.slope_sd(3) == s.slope_sd(4) && ...
                s.sd.id.scale(1) == s.sd.id.scale(2) && s.sd.id.scale(3) == s.sd.id.scale(4) && ...
                strcmp(s.sd.id.family, 'halft3');
            for block = {'trl', 'occ', 'tid', 'oid', 'to'}
                pairsEqual = pairsEqual && s.sd.(block{1}).scale(1) == s.sd.(block{1}).scale(2);
            end
            assert(pairsEqual, 'PsyRATGamma1516Prior:spec', ...
                'The program states one scale per pair of events; this configuration differs within a pair.');
            tailLine = @(block) sprintf('target += -dot_self(square(sd_%s / %.17g)); // proper quartic SD tail', block, s.tail);
            lkjLine = @(block) sprintf('L_%s ~ lkj_corr_cholesky(%g);', block, s.lkj);
            sdLine = @(block, family, scale) localSdStatement(block, family, scale);
            rows = struct('stan', {}, 'dimension', {}, 'prior', {}, 'lines', {}, 'text', {});
            add = @(rows, stan, dimension, prior, lines, text) [rows, struct('stan', stan, 'dimension', dimension, ...
                'prior', prior, 'lines', lines, 'text', {text})];
            rows = add(rows, 'b', 2, sprintf('normal(mu_prior_center[e], %g)', s.intercept_sd(1)), 99, ...
                {sprintf('b ~ normal(mu_prior_center, %g);', s.intercept_sd(1))});
            rows = add(rows, 'b_sigma', 2, sprintf('normal(log_sigma_prior_center[e], %g)', s.intercept_sd(3)), 100, ...
                {sprintf('b_sigma ~ normal(log_sigma_prior_center, %g);', s.intercept_sd(3))});
            rows = add(rows, 'b_dim', 'KDIM', sprintf('normal(0, %g)', s.slope_sd(1)), 116, ...
                {sprintf('b_dim ~ normal(0, %g);', s.slope_sd(1))});
            rows = add(rows, 'b_sigma_dim', 'KDIM', sprintf('normal(0, %g)', s.slope_sd(3)), 117, ...
                {sprintf('b_sigma_dim ~ normal(0, %g);', s.slope_sd(3))});
            rows = add(rows, 'sd_id[1], sd_id[2]', 2, localSdLabel(s.sd.id.family, s.sd.id.scale(1), s.tail), [101 102 118], ...
                {sprintf('sd_id[1] ~ student_t(3, 0, %g);', s.sd.id.scale(1)), ...
                 sprintf('sd_id[2] ~ student_t(3, 0, %g);', s.sd.id.scale(2)), tailLine('id')});
            rows = add(rows, 'sd_id[3], sd_id[4]', 2, localSdLabel(s.sd.id.family, s.sd.id.scale(3), s.tail), [103 104 118], ...
                {sprintf('sd_id[3] ~ student_t(3, 0, %g);', s.sd.id.scale(3)), ...
                 sprintf('sd_id[4] ~ student_t(3, 0, %g);', s.sd.id.scale(4)), tailLine('id')});
            rows = add(rows, 'L_id', 6, sprintf('LKJ(%g), 4 x 4', s.lkj), 105, {lkjLine('id')});
            % The five two-column blocks: SD line, correlation line, tail line.
            two = {'trl', 106, 107, 119; 'occ', 108, 109, 120; 'tid', 110, 111, 121; ...
                   'oid', 112, 113, 122; 'to', 114, 115, 123};
            for k = 1:size(two, 1)
                block = two{k, 1}; one = s.sd.(block);
                rows = add(rows, ['sd_' block], 2, localSdLabel(one.family, one.scale(1), s.tail), [two{k, 2} two{k, 4}], ...
                    {sdLine(block, one.family, one.scale(1)), tailLine(block)});
                rows = add(rows, ['L_' block], 1, sprintf('LKJ(%g), 2 x 2', s.lkj), two{k, 3}, {lkjLine(block)});
            end
        end

        %==================================================================
        % Sampling
        %==================================================================
        function h = draw(spec, stream, nmod)
            % One complete hyperparameter set from the joint prior.
            %
            %   spec    prior configuration (shippedSpec, realisticSpec, ...)
            %   stream  RandStream object that supplies every random number
            %   nmod    number of moderators, 1 or 2 (2 adds their product,
            %           so the model has 1 or 3 moderator terms)
            %
            % The result has the fields that pick documents. One call
            % consumes the stream exactly as drawMany(spec, stream, 1, nmod).
            h = PsyRATGamma1516Prior.pick(PsyRATGamma1516Prior.drawMany(spec, stream, 1, nmod), 1);
        end

        function H = drawMany(spec, stream, n, nmod)
            % N independent hyperparameter sets from the joint prior, stored
            % with one set per row (or per page for matrices).
            %
            % Fields of H:
            %   n, nmod, nterm, kdim   counts (nterm = 1 or 3 moderator terms;
            %                          kdim = 2 * nterm)
            %   b            n x 2     log-mean intercepts, events 1 and 2
            %   b_sigma      n x 2     log residual-SD intercepts
            %   b_dim        n x kdim  moderator coefficients of the log mean,
            %                          in Stan's order: element 2*j - 2 + e is
            %                          moderator term j of event e
            %   b_sigma_dim  n x kdim  the same for the log residual SD
            %   sd_id        n x 4     person SDs (2 log means, 2 log SDs)
            %   sd_trl, sd_occ, sd_tid, sd_oid, sd_to   n x 2 each
            %   cor_id       4 x 4 x n correlation matrices of the person block
            %   cor_trl, cor_occ, cor_tid, cor_oid, cor_to   2 x 2 x n each
            %   L_id, L_trl, ...       lower Cholesky factors of those matrices
            %
            % Order in which the stream is consumed (fixed, so that a seed
            % determines the result): b, b_sigma, b_dim, b_sigma_dim; then the
            % SDs block by block (id, trl, occ, tid, oid, to), element by
            % element; then the correlation matrices in the same block order.
            % Row k of drawMany(spec, stream, n, nmod) is NOT the k-th result
            % of repeated calls to draw: the two consume the stream in a
            % different order. Both are draws from the same joint prior.
            PsyRATGamma1516Prior.validateSpec(spec);
            assert(isa(stream, 'RandStream') && isscalar(stream), 'PsyRATGamma1516Prior:stream', ...
                'A RandStream object is required. This class never uses the global stream.');
            assert(isnumeric(n) && isscalar(n) && n >= 1 && n == fix(n), 'PsyRATGamma1516Prior:count', ...
                'The number of sets must be a positive integer.');
            assert(isnumeric(nmod) && isscalar(nmod) && any(nmod == [1 2]), 'PsyRATGamma1516Prior:moderators', ...
                'The number of moderators must be 1 or 2.');
            nterm = 1 + 2 * (nmod == 2);           % z1, or z1, z2 and z1 * z2
            kdim = 2 * nterm;                      % one coefficient per term and event
            H = struct('n', n, 'nmod', nmod, 'nterm', nterm, 'kdim', kdim);

            % ---- coefficients: independent normal priors ------------------
            center = reshape(spec.center, 1, 4);
            interceptSd = reshape(spec.intercept_sd, 1, 4);
            slopeSd = reshape(spec.slope_sd, 1, 4);
            H.b = center(1:2) + interceptSd(1:2) .* randn(stream, n, 2);
            H.b_sigma = center(3:4) + interceptSd(3:4) .* randn(stream, n, 2);
            % Stan interleaves the events within each moderator term, so the
            % prior SD pattern (event 1, event 2) repeats once per term.
            H.b_dim = repmat(slopeSd(1:2), 1, nterm) .* randn(stream, n, kdim);
            H.b_sigma_dim = repmat(slopeSd(3:4), 1, nterm) .* randn(stream, n, kdim);

            % ---- SDs: core times quartic tail factor, by rejection --------
            [blocks, dims] = localBlocks();
            for b = 1:numel(blocks)
                one = spec.sd.(blocks{b});
                draws = zeros(n, dims(b));
                for k = 1:dims(b)
                    draws(:, k) = localTemperedSd(stream, one.family, one.scale(k), spec.tail, n);
                end
                H.(['sd_' blocks{b}]) = draws;
            end

            % ---- correlation matrices: LKJ by the C-vine construction -----
            for b = 1:numel(blocks)
                [L, R] = localLkj(stream, dims(b), spec.lkj, n);
                H.(['L_' blocks{b}]) = L;
                H.(['cor_' blocks{b}]) = R;
            end
        end

        function h = pick(H, k)
            % Set number K of a batch from drawMany, as one hyperparameter
            % set: the coefficient and SD fields become row vectors and the
            % correlation fields become single matrices. This is the form
            % that PsyRATGamma1516Generator.generate takes.
            assert(isstruct(H) && isfield(H, 'n') && isnumeric(k) && isscalar(k) && k >= 1 && k <= H.n && k == fix(k), ...
                'PsyRATGamma1516Prior:pick', 'The set index must be an integer between 1 and the number of sets.');
            h = struct('n', 1, 'nmod', H.nmod, 'nterm', H.nterm, 'kdim', H.kdim);
            for f = {'b', 'b_sigma', 'b_dim', 'b_sigma_dim'}
                h.(f{1}) = H.(f{1})(k, :);
            end
            blocks = localBlocks();
            for b = 1:numel(blocks)
                h.(['sd_' blocks{b}]) = H.(['sd_' blocks{b}])(k, :);
                h.(['L_' blocks{b}]) = H.(['L_' blocks{b}])(:, :, k);
                h.(['cor_' blocks{b}]) = H.(['cor_' blocks{b}])(:, :, k);
            end
        end

        function h = medianSet(spec, nmod)
            % The hyperparameter set at the marginal prior medians: every
            % intercept at its center, every moderator coefficient at zero,
            % every SD at the median of its prior, and every correlation at
            % zero (each correlation has a prior that is symmetric about
            % zero). Check A3 and check A5 of Draft 7 use "the medians of the
            % realistic-region priors" as one of their three parameter sets
            % (lines 290 to 291 and 312).
            %
            % The SD medians solve CDF(sd) = 0.5, with the CDF obtained by
            % numerical quadrature of the prior density. This uses no random
            % number.
            PsyRATGamma1516Prior.validateSpec(spec);
            assert(isnumeric(nmod) && isscalar(nmod) && any(nmod == [1 2]), 'PsyRATGamma1516Prior:moderators', ...
                'The number of moderators must be 1 or 2.');
            nterm = 1 + 2 * (nmod == 2); kdim = 2 * nterm;
            h = struct('n', 1, 'nmod', nmod, 'nterm', nterm, 'kdim', kdim);
            h.b = reshape(spec.center(1:2), 1, 2);
            h.b_sigma = reshape(spec.center(3:4), 1, 2);
            h.b_dim = zeros(1, kdim);
            h.b_sigma_dim = zeros(1, kdim);
            [blocks, dims] = localBlocks();
            for b = 1:numel(blocks)
                one = spec.sd.(blocks{b});
                value = zeros(1, dims(b));
                for k = 1:dims(b)
                    value(k) = localSdQuantile(0.5, one.family, one.scale(k), spec.tail);
                end
                h.(['sd_' blocks{b}]) = value;
                h.(['L_' blocks{b}]) = eye(dims(b));
                h.(['cor_' blocks{b}]) = eye(dims(b));
            end
        end

        function g = gammaUnit(stream, shape)
            % Gamma(shape, 1) draws from an explicit stream, one per element
            % of SHAPE (any array of positive finite values).
            %
            % Method of Marsaglia and Tsang (2000). For a shape a >= 1, set
            % d = a - 1/3 and c = 1 / sqrt(9 * d); draw a standard normal x
            % and a uniform u; set v = (1 + c * x)^3; if v > 0 and
            % log(u) < x^2 / 2 + d - d * v + d * log(v), return d * v;
            % otherwise draw again. For a < 1, draw with shape a + 1 and
            % multiply by u^(1 / a) with a further uniform u (their boost for
            % small shapes). Both steps are exact, so the result has the
            % Gamma distribution, not an approximation to it.
            %
            % The loop below redraws only the elements not yet accepted, so
            % the cost is a little more than one normal and one uniform draw
            % per element.
            assert(isa(stream, 'RandStream') && isscalar(stream), 'PsyRATGamma1516Prior:stream', ...
                'A RandStream object is required. This class never uses the global stream.');
            assert(isnumeric(shape) && isreal(shape) && all(isfinite(shape(:)) & shape(:) > 0), ...
                'PsyRATGamma1516Prior:shape', 'Gamma shapes must be finite and positive.');
            g = zeros(size(shape));
            small = shape < 1;                       % elements that need the boost
            a = shape;
            a(small) = a(small) + 1;
            d = a - 1 / 3;
            c = 1 ./ sqrt(9 * d);
            todo = reshape(find(true(size(shape))), [], 1);   % linear indices still to draw
            while ~isempty(todo)
                m = numel(todo);
                x = randn(stream, m, 1);
                u = rand(stream, m, 1);
                dNow = reshape(d(todo), [], 1);
                v = (1 + reshape(c(todo), [], 1) .* x) .^ 3;
                accept = false(m, 1);
                positive = v > 0;                    % the cube must be positive for the logarithm
                accept(positive) = log(u(positive)) < 0.5 * x(positive) .^ 2 + dNow(positive) ...
                    - dNow(positive) .* v(positive) + dNow(positive) .* log(v(positive));
                g(todo(accept)) = dNow(accept) .* v(accept);
                todo = todo(~accept);
            end
            if any(small(:))
                u = rand(stream, nnz(small), 1);
                g(small) = g(small) .* reshape(u, size(g(small))) .^ (1 ./ shape(small));
            end
        end

        %==================================================================
        % Log density (written apart from the samplers, for the tests)
        %==================================================================
        function out = logDensity(H, spec)
            % Normalized log density of the joint prior at each hyperparameter
            % set of H (a batch from drawMany, or one set from draw or pick).
            %
            % This evaluator shares no code with the samplers: it states the
            % densities, the samplers state constructions. Agreement between
            % the two is therefore evidence about both.
            %
            % Measures. Coefficients: Lebesgue measure. SDs: Lebesgue measure
            % on sd > 0. Correlation matrices: Lebesgue measure on the
            % strictly upper-triangular correlations, where the LKJ density is
            % proportional to det(R)^(eta - 1). (Stan states the same prior on
            % the Cholesky factor, which adds a Jacobian that does not depend
            % on eta; that term is not part of the density on R.)
            %
            % Fields of OUT (n x 1 unless noted):
            %   total         log density of the whole set
            %   coefficients  part from the intercepts and moderator coefficients
            %   sd, lkj       parts from the 14 SDs and the 6 correlation matrices
            %   sdByBlock, lkjByBlock   n x 6, blocks id, trl, occ, tid, oid, to
            PsyRATGamma1516Prior.validateSpec(spec);
            n = size(H.b, 1);
            kdim = size(H.b_dim, 2);
            assert(any(kdim == [2 6]) && size(H.b_sigma_dim, 2) == kdim, 'PsyRATGamma1516Prior:hyper', ...
                'The moderator coefficients must have 2 or 6 columns.');
            nterm = kdim / 2;
            center = reshape(spec.center, 1, 4);
            interceptSd = reshape(spec.intercept_sd, 1, 4);
            slopeSd = reshape(spec.slope_sd, 1, 4);
            normalLog = @(x, m, s) -0.5 * ((x - m) ./ s) .^ 2 - log(s) - 0.5 * log(2 * pi);
            out = struct();
            out.coefficients = sum(normalLog(H.b, center(1:2), interceptSd(1:2)), 2) ...
                + sum(normalLog(H.b_sigma, center(3:4), interceptSd(3:4)), 2) ...
                + sum(normalLog(H.b_dim, 0, repmat(slopeSd(1:2), 1, nterm)), 2) ...
                + sum(normalLog(H.b_sigma_dim, 0, repmat(slopeSd(3:4), 1, nterm)), 2);
            [blocks, dims] = localBlocks();
            out.sdByBlock = zeros(n, numel(blocks));
            out.lkjByBlock = zeros(n, numel(blocks));
            for b = 1:numel(blocks)
                one = spec.sd.(blocks{b});
                sd = H.(['sd_' blocks{b}]);
                assert(isequal(size(sd), [n dims(b)]), 'PsyRATGamma1516Prior:hyper', ...
                    'sd_%s must have %d columns.', blocks{b}, dims(b));
                for k = 1:dims(b)
                    out.sdByBlock(:, b) = out.sdByBlock(:, b) ...
                        + PsyRATGamma1516Prior.sdLogDensity(sd(:, k), one.family, one.scale(k), spec.tail);
                end
                R = H.(['cor_' blocks{b}]);
                logNormalizer = PsyRATGamma1516Prior.lkjLogNormalizer(dims(b), spec.lkj);
                for i = 1:n
                    out.lkjByBlock(i, b) = (spec.lkj - 1) * localLogDet(R(:, :, i)) - logNormalizer;
                end
            end
            out.sd = sum(out.sdByBlock, 2);
            out.lkj = sum(out.lkjByBlock, 2);
            out.total = out.coefficients + out.sd + out.lkj;
        end

        function lp = sdLogDensity(sd, family, scale, tail)
            % Normalized log density of one SD prior at the values SD:
            % log core(sd) - (sd / tail)^4 - log Z, where Z is the integral
            % of core * factor over sd > 0 and
            %   half-t(3) core   (1 + (sd / scale)^2 / 3)^(-2)
            %   half-normal core exp(-sd^2 / (2 * scale^2)).
            % A value that is not positive has log density -Inf.
            lp = localSdLogKernel(sd, family, scale, tail) - localSdLogNormalizer(family, scale, tail);
            lp(~(sd > 0)) = -Inf;
        end

        function logZ = lkjLogNormalizer(K, eta)
            % Log of the integral of det(R)^(eta - 1) over K x K correlation
            % matrices, with respect to Lebesgue measure on the K * (K - 1) / 2
            % correlations. In the partial-correlation coordinates of
            % Lewandowski, Kurowicka, and Joe (2009) the integral factorizes:
            % tree j (j = 1, ..., K - 1) holds K - j partial correlations,
            % each contributing the integral over (-1, 1) of
            % (1 - z^2)^(beta_j - 1), which is 2^(2 * beta_j - 1) * B(beta_j, beta_j),
            % with beta_j = eta + (K - 1 - j) / 2. For eta = 1 the result is
            % the volume of the set of correlation matrices: 2 for K = 2 and
            % pi^2 / 2 for K = 3.
            assert(isnumeric(K) && isscalar(K) && K >= 2 && K == fix(K) && isnumeric(eta) && isscalar(eta) && eta > 0, ...
                'PsyRATGamma1516Prior:lkj', 'The dimension must be an integer of at least 2 and the shape positive.');
            logZ = 0;
            for j = 1:(K - 1)
                beta = eta + (K - 1 - j) / 2;
                logBeta = 2 * gammaln(beta) - gammaln(2 * beta);        % log B(beta, beta)
                logZ = logZ + (K - j) * ((2 * beta - 1) * log(2) + logBeta);
            end
        end
    end
end

%==========================================================================
% local functions
%==========================================================================
function [blocks, dims] = localBlocks()
% The six random-effect blocks in the order of the Stan program, and the
% number of columns of each (the person block has two log means and two log
% residual SDs; the others have one column per event).
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'};
dims = [4 2 2 2 2 2];
end

function text = localSdStatement(block, family, scale)
% The Stan statement of an SD prior core as the builder prints it.
switch family
    case 'halft3',     text = sprintf('sd_%s ~ student_t(3, 0, %g);', block, scale);
    case 'halfnormal', text = sprintf('sd_%s ~ normal(0, %g);', block, scale);
    otherwise, error('PsyRATGamma1516Prior:spec', 'Unknown SD prior family %s.', family);
end
end

function text = localSdLabel(family, scale, tail)
% An SD prior in words, for the table.
switch family
    case 'halft3',     core = sprintf('half-t(3, 0, %g)', scale);
    case 'halfnormal', core = sprintf('half-normal(0, %g)', scale);
    otherwise, error('PsyRATGamma1516Prior:spec', 'Unknown SD prior family %s.', family);
end
text = sprintf('%s * exp(-(sd / %g)^4)', core, tail);
end

function s = localTemperedSd(stream, family, scale, tail, n)
% N draws from the density proportional to core(s) * exp(-(s / tail)^4) on
% s > 0, by rejection from the core.
%
% Why this is exact. A candidate s is drawn from the core and kept with
% probability exp(-(s / tail)^4), which lies in (0, 1]. The density of a
% kept candidate is then proportional to core(s) times that probability,
% which is the target. Candidates that are not kept are discarded and
% replaced by fresh draws; nothing is reused.
s = zeros(n, 1);
todo = (1:n)';                               % draws still to be filled
while ~isempty(todo)
    m = numel(todo);
    switch family
        case 'halft3'
            % |t| with 3 degrees of freedom: a standard normal over the root
            % of an independent chi-square(3) variate divided by 3, with the
            % chi-square built from three further standard normals.
            z = randn(stream, m, 4);
            candidate = scale * abs(z(:, 1)) ./ sqrt(sum(z(:, 2:4) .^ 2, 2) / 3);
        case 'halfnormal'
            candidate = scale * abs(randn(stream, m, 1));
        otherwise
            error('PsyRATGamma1516Prior:spec', 'Unknown SD prior family %s.', family);
    end
    % rand is strictly between 0 and 1, so an infinite tail constant (factor
    % equal to 1) accepts every candidate, and a factor that underflows to 0
    % accepts none.
    accept = rand(stream, m, 1) < exp(-(candidate / tail) .^ 4);
    s(todo(accept)) = candidate(accept);
    todo = todo(~accept);
end
end

function [L, R] = localLkj(stream, K, eta, n)
% N correlation matrices from the LKJ(eta) distribution of dimension K, as
% lower Cholesky factors L (K x K x n) and matrices R = L * L' (K x K x n).
%
% C-vine construction of Lewandowski, Kurowicka, and Joe (2009), in Cholesky
% form. Write z(j, i), j < i, for the partial correlation of variables j and
% i given variables 1 to j - 1. Under LKJ(eta) these are independent and
% (z(j, i) + 1) / 2 has a Beta(beta_j, beta_j) distribution with
% beta_j = eta + (K - 1 - j) / 2. Row i of the Cholesky factor is
%   L(i, j) = z(j, i) * sqrt(1 - L(i, 1)^2 - ... - L(i, j - 1)^2),  j < i,
%   L(i, i) = sqrt(1 - L(i, 1)^2 - ... - L(i, i - 1)^2),
% and the remaining variance 1 - sum of squares equals the product of
% (1 - z(k, i)^2) over the columns k already filled. For K = 2 this reduces
% to one correlation r with (r + 1) / 2 distributed Beta(eta, eta).
L = zeros(K, K, n);
L(1, 1, :) = 1;
for i = 2:K
    remaining = ones(n, 1);                  % variance of variable i not yet explained
    for j = 1:(i - 1)
        beta = eta + (K - 1 - j) / 2;
        g1 = PsyRATGamma1516Prior.gammaUnit(stream, beta * ones(n, 1));
        g2 = PsyRATGamma1516Prior.gammaUnit(stream, beta * ones(n, 1));
        z = 2 * (g1 ./ (g1 + g2)) - 1;       % partial correlation on (-1, 1)
        L(i, j, :) = reshape(z .* sqrt(remaining), 1, 1, n);
        remaining = remaining .* (1 - z .^ 2);
    end
    L(i, i, :) = reshape(sqrt(remaining), 1, 1, n);
end
% R = L * L', entry by entry (K is 2 or 4, so plain loops are clearest).
R = zeros(K, K, n);
for a = 1:K
    for b = a:K
        entry = sum(L(a, :, :) .* L(b, :, :), 2);
        R(a, b, :) = entry;
        R(b, a, :) = entry;
    end
    % The row of L has unit length by construction; write the exact 1 so that
    % rounding does not leave a diagonal of 1 - 1e-16.
    R(a, a, :) = 1;
end
end

function lk = localSdLogKernel(sd, family, scale, tail)
% Log of core(sd) * exp(-(sd / tail)^4), without the normalizing constant.
switch family
    case 'halft3',     lk = -2 * log1p((sd ./ scale) .^ 2 / 3);
    case 'halfnormal', lk = -sd .^ 2 ./ (2 * scale ^ 2);
    otherwise, error('PsyRATGamma1516Prior:spec', 'Unknown SD prior family %s.', family);
end
lk = lk - (sd ./ tail) .^ 4;
end

function upper = localSdUpper(scale, tail)
% A point beyond which the SD prior has no mass in double precision: with a
% finite tail constant, exp(-(5.3)^4) is below the smallest positive double.
% Without the factor, 1e6 scales leaves a half-t(3) tail mass below 1e-17.
if isinf(tail)
    upper = 1e6 * scale;
else
    upper = 5.3 * tail;
end
end

function logZ = localSdLogNormalizer(family, scale, tail)
% Log of the integral of the kernel over sd > 0.
if isinf(tail)
    % Closed forms of the cores: scale * sqrt(3) * pi / 4 for the half-t(3)
    % kernel (substitute sd = scale * sqrt(3) * tan(theta)), and
    % scale * sqrt(pi / 2) for the half-normal kernel.
    switch family
        case 'halft3',     logZ = log(scale * sqrt(3) * pi / 4);
        case 'halfnormal', logZ = log(scale * sqrt(pi / 2));
        otherwise, error('PsyRATGamma1516Prior:spec', 'Unknown SD prior family %s.', family);
    end
else
    logZ = log(localSdIntegral(family, scale, tail, localSdUpper(scale, tail)));
end
end

function value = localSdIntegral(family, scale, tail, upper)
% Integral of the kernel from 0 to UPPER by adaptive quadrature. Waypoints
% at multiples of the scale tell the integrator where the density varies.
kernel = @(s) exp(localSdLogKernel(s, family, scale, tail));
waypoints = scale * [0.25 0.5 1 2 4 8 16 32 64];
waypoints = waypoints(waypoints < upper);
value = integral(kernel, 0, upper, 'Waypoints', waypoints, 'RelTol', 1e-12, 'AbsTol', 0);
end

function q = localSdQuantile(p, family, scale, tail)
% The value at which the CDF of the SD prior equals P, by root finding on
% the quadrature CDF. The CDF is continuous and increasing, it is 0 at 0 and
% 1 at the upper point, so the bracket always contains exactly one root.
upper = localSdUpper(scale, tail);
total = localSdIntegral(family, scale, tail, upper);
gap = @(s) localSdIntegral(family, scale, tail, s) / total - p;
q = fzero(gap, [scale * 1e-9, min(upper, 1e3 * scale)], optimset('TolX', 1e-13));
end

function value = localLogDet(R)
% Log determinant of a correlation matrix through its Cholesky factor. A
% matrix that is not positive definite is refused.
[factor, flag] = chol(R, 'lower');
assert(flag == 0, 'PsyRATGamma1516Prior:correlation', 'A correlation matrix is not positive definite.');
value = 2 * sum(log(diag(factor)));
end
