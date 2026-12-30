classdef PsyRATGammaDifftrtDensityReference
    % Independent dense reference for the log density of the Gamma location-scale
    % two-facet dynamic difference programs (analyses 15 and 16) that are kept in
    % tests/fixtures/gamma_difftrt. The recorded fits of these analyses were made
    % with the last of them (recordedProgram). The program that is fitted now samples
    % the same model in other coordinates and is compared with its plain form in
    % tests/fixtures/gamma_trt.
    %
    % Why this exists. Those programs sample a collapsed and partially
    % noncentered form of a plain model in which every effect of the six blocks
    % (person, occasion, trial, and their three two-way interactions) is Gaussian,
    % the coefficients have independent normal priors, and the likelihood depends
    % on the effects only through the linear predictor. The quantities the program
    % saves (person totals and zero-sum effects) are LINEAR functions K = L*theta
    % of the plain effects theta. Therefore, at any draw,
    %
    %   log p_program = log N(K; L*m, L*Sigma*L')        collapsed Gaussian prior
    %                 + sum of log det S over rows       partial noncentering
    %                 + log likelihood + log hyperprior + constant,
    %
    % where Sigma is the block-diagonal covariance of the plain effects. This class
    % evaluates the right-hand side by dense linear algebra, without reproducing
    % how the program organizes its prior, and compares it with the log density
    % that CmdStan itself reports (method log_prob). The check passes when the
    % difference is the same constant at every draw. A wrong covariance, a wrong
    % divisor in the grand-mean bookkeeping, or a wrong Jacobian makes the
    % difference vary from draw to draw.
    %
    % What the identity cannot see: errors in generated quantities that recover
    % original effects. Two further checks cover part of that ground.
    %   report.recovery     the regenerated plain effects (coefficients, person
    %                       effects, and the five other blocks) reproduce the
    %                       sampled person totals and zero-sum effects at every
    %                       draw. This is algebra: any regenerated value that
    %                       solves the same linear equations passes.
    %   report.conditional  the conditional mean and covariance of the
    %                       coefficients that the program reports agree with
    %                       dense Gaussian conditioning on the sampled
    %                       coordinates. This sees a wrong covariance factor in
    %                       the generated quantities, which the first check
    %                       cannot.
    % Neither checks the random part of the regenerated draws (that the fresh
    % normal variates enter with the right factor), nor the conditional law of
    % the regenerated grand means and person projections. Those need a test on
    % repeated draws.
    %
    % Numerical tolerance. The reference factors a dense covariance whose condition
    % number grows as an SD approaches zero (a short warmup can visit such states),
    % and the program's own arithmetic is subject to the same conditioning. The
    % allowed difference at a draw is 1e-9 + 1e-14 * cond. The multiplier is
    % calibrated, not derived: in three recorded runs of the smallest incomplete
    % test design (180 draws, condition numbers from 9e2 to 1e9) the largest
    % observed ratio of difference to condition number was 1.4e-15, and the
    % largest difference among draws with a condition number below 1e6 was
    % 4.5e-10. report.excess is the largest ratio of a draw's difference (from the
    % median difference) to its allowance; the identity holds when it is below 1.
    % An error that exists only where an SD is near zero and stays below the
    % allowance there would pass. report.deviation, the largest difference from
    % the mean difference, is kept for reporting.
    %
    % The reference never calls a production variance or reliability calculator.
    % It reads the data exactly as CmdStan reads them (the R dump written by
    % mstan.rdump), not the in-memory values.
    %
    % Cell-coordinate mode (prior.coordinates = 'cell'). A second
    % parameterization of the same model samples different coordinates:
    %   - for every participant, the 2*NOCC person-by-occasion cell totals of the
    %     two events, y_p = (L_p')^-1 u_p with L_p*L_p' = V^-1 + D_p, where V is
    %     the nominal prior covariance of one participant's cells (the person
    %     effect common to the occasions plus the person-by-occasion effect) and
    %     D_p holds the fixed information constants of that participant's cells
    %     (zero for a cell without observations);
    %   - person log residual-SD totals directly;
    %   - trial totals, person-by-trial effects, and the doubly centered
    %     trial-by-occasion grid through the symmetric partial noncentering
    %     H = w*(Sigma^-1 + C)^(-1/2), row by row.
    % The occasion interactions live on their full grids, so that the plain
    % model's effect vector and the linear map L differ from the first mode. In
    % this mode the reference rebuilds the kept coordinates K from the SAMPLED
    % coordinates with its own dense algebra (it does not read the program's
    % transformed parameters), adds the log Jacobians of those maps, and compares
    % as above. A program whose maps differ from the ones stated here fails.
    % Origins of the sampled coordinates: prior.cell_origin = 'centers' (the
    % intercept prior centers; default) or 'sample' (the log of each event's
    % sample mean and of its sample SD, as the prototype fixture computes them).
    %
    % Further checks in cell-coordinate mode, for a program that reports them:
    %   report.saved      the cell totals and person totals that the program
    %                     saves equal the ones the reference rebuilds from the
    %                     sampled coordinates;
    %   report.recovery   the person log residual-SD totals equal the coefficient
    %                     part plus the regenerated person effects (columns 3
    %                     and 4 of r_id, or the prototype's r_id_scale);
    %   report.copies     the coefficient outputs that consumers read (b,
    %                     b_sigma, b_dim, b_sigma_dim, b_conditional_mean,
    %                     b_conditional_covariance) are the entries of B and of
    %                     its reported conditional moments that they are stated
    %                     to be;
    %   report.joint      the saved joint log likelihood of the scores
    %                     (joint_log_lik and joint_log_lik_event) against the
    %                     Gamma log likelihood that the reference computes from
    %                     its own predictor, in total and per event; largest
    %                     absolute error, with the per-draw errors in
    %                     report.joint_errors. Unlike the density identity, this
    %                     comparison has no free constant. NaN for a program that
    %                     does not save those outputs (the older fixtures);
    %                     report.has_joint says whether it does. A non-finite
    %                     saved or reference value makes the maxima NaN and is
    %                     listed by its row of draws.csv in report.joint_nonfinite;
    %                     report.joint_nfinite counts the compared draws at which
    %                     every value is finite;
    %   modelBlockLikelihood(...)  the same saved outputs against the
    %                     likelihood term of the model block itself, obtained
    %                     from CmdStan's log density of programs whose
    %                     likelihood statement is removed or restricted to one
    %                     event;
    %   regenerated(...)  the test on repeated draws that the first mode lacks.
    %                     At one fixed state of the sampled coordinates the
    %                     generated quantities are drawn many times (CmdStan's
    %                     fixed_param sampler), and the sample mean and
    %                     covariance of the regenerated coefficients, person
    %                     effects and occasion effects are compared with the
    %                     Gaussian conditional distribution of those plain
    %                     effects given the kept coordinates, computed by dense
    %                     conditioning. This sees a wrong factor on the fresh
    %                     normal variates and a wrong conditional mean.
    %   regeneratedMap(...)  the same comparison without Monte Carlo error. The
    %                     program also saves the random numbers it draws, and the
    %                     conditional mean and covariance are solved from the
    %                     draws. This sees errors that are too small, at the
    %                     state examined, for a finite number of draws.

    methods (Static)

        function prior = defaultPrior()
            % Prior constants of the emitted program, stated independently of the
            % builder. A test that passes these asserts that production emits them.
            prior = struct( ...
                'center', [], ...                                   % intercept prior means (2 log means, 2 log SDs); empty = the data-derived centers in the data file (owner ruling R2)
                'intercept_sd', 0.5, ...                            % intercept prior SD: one value for all four, or one per column
                'lkj', 1, ...                                       % shape of the LKJ prior of every correlation matrix
                'slope_sd', [0.5 0.5 0.25 0.25], ...                % moderator coefficient prior SDs by column
                'tail', 1, ...                                      % quartic tail constant c in exp(-(sd/c)^4)
                'information', 11, ...                              % fixed information constant per observation
                'sd', struct( ...                                   % SD priors by block: family and scale per element
                    'id',  struct('family', 'halft3', 'scale', [0.35 0.35 0.5 0.5]), ...
                    'trl', struct('family', 'halft3', 'scale', [0.35 0.35]), ...
                    'occ', struct('family', 'halfnormal', 'scale', [0.15 0.15]), ... % owner ruling R1
                    'tid', struct('family', 'halft3', 'scale', [0.35 0.35]), ...
                    'oid', struct('family', 'halft3', 'scale', [0.35 0.35]), ...
                    'to',  struct('family', 'halft3', 'scale', [0.35 0.35])));
        end

        function prior = stageFivePrior()
            % Prior constants of the program fitted at the stage-5 qualification
            % (before the rulings): half-t(3, 0, 0.35) on the occasion SDs and
            % fixed intercept prior centers.
            prior = PsyRATGammaDifftrtDensityReference.defaultPrior();
            prior.sd.occ = struct('family', 'halft3', 'scale', [0.35 0.35]);
            prior.center = [1.70475 1.70475 0.606136 0.606136];
        end

        function prior = cellPrototypePrior()
            % Prior constants and coordinates of the cell-coordinate prototype
            % kept as a fixture (tests/fixtures/gamma_difftrt/cell_prototype_g.stan):
            % the stage-5 prior, cell coordinates, and origins computed from the
            % scores as that program computes them.
            prior = PsyRATGammaDifftrtDensityReference.stageFivePrior();
            prior.coordinates = 'cell';
            prior.cell_origin = 'sample';
        end

        function prior = cellPrior()
            % Prior constants and coordinates of the program of the recorded
            % fits (recordedProgram): the default prior, cell coordinates, and
            % the intercept prior centers as origins of the sampled coordinates.
            prior = PsyRATGammaDifftrtDensityReference.defaultPrior();
            prior.coordinates = 'cell';
            prior.cell_origin = 'centers';
        end

        function tbl = designTable(design, nmod)
            % Small unbalanced table for the integration tests: 6 participants,
            % 2 to 5 trials per cell, more in the second event, unequal counts
            % between cells. Designs: 'complete', 'one_missing' and 'holes' have
            % three occasions; 'two_complete' and 'two_missing' have two. In the
            % incomplete designs whole participant-by-occasion cells are dropped
            % (both events together, as the production guards require). NMOD is
            % the number of moderators (1 or 2).
            stream = RandStream('mt19937ar', 'Seed', 20261116);
            nsub = 6; nocc = 3;
            if strncmp(design, 'two_', 4), nocc = 2; end
            keep = true(nsub, nocc);
            switch design
                case {'complete', 'two_complete'}
                case 'one_missing', keep(2, 3) = false;
                case 'holes',       keep(1, 2:3) = false; keep(4, 1) = false; keep(2, 3) = false;
                case 'two_missing', keep(2, 2) = false; keep(5, 1) = false;
                otherwise, error('densityReference:design', 'Unknown design %s.', design);
            end
            id = []; event = {}; time = {}; meas = []; dim1 = []; dim2 = [];
            z1 = linspace(-1, 1, nsub); z2 = cos(1:nsub);
            for p = 1:nsub
                for o = 1:nocc
                    if ~keep(p, o), continue; end
                    for e = 1:2
                        n = 2 + mod(p + o + e, 3) + (e == 2);          % 2 to 5 trials, more in event 2
                        if strcmp(design, 'holes') && o == 3, n = min(n, 3); end
                        for k = 1:n
                            id(end+1, 1) = p; event{end+1, 1} = char('A' + e - 1); time{end+1, 1} = sprintf('O%d', o); %#ok<AGROW>
                            meas(end+1, 1) = 4 * exp(0.1 * p - 0.05 * o + 0.2 * e) * (-log(rand(stream)) - log(rand(stream))) / 2; %#ok<AGROW>
                            dim1(end+1, 1) = z1(p); dim2(end+1, 1) = z2(p); %#ok<AGROW>
                        end
                    end
                end
            end
            tbl = table(id, event, time, meas, dim1);
            if nmod == 2, tbl.dim2 = dim2; end
        end

        function report = cellAlgebra(d, prior, seed)
            % Self-checks of the cell-coordinate algebra on design D; no CmdStan.
            %   report.predictor    largest difference between the plain model's linear
            %                       predictor and the one rebuilt from the kept
            %                       coordinates of the full-grid layout
            %   report.roundtrip    largest change of the kept coordinates after mapping
            %                       them to sampled coordinates and back
            %   report.root         relative error of S*S against inv(inv(Sigma) + diag(c))
            %   report.person       relative error of the covariance implied by the
            %                       per-person map without information against V
            %   report.origin       origins of the sampled coordinates (2 log means, 2 log SDs)
            %   report.ncoordinates number of kept coordinates
            stream = RandStream('mt19937ar', 'Seed', seed);
            if isempty(prior.center), prior.center = d.center; end
            c = localCellConstants(d, prior);
            layout = localLayoutGrid(d);
            L = localLinearMapGrid(d, layout);
            report = struct('personMarginal', 0, 'personCross', 0, 'predictor', 0, 'roundtrip', 0, 'root', 0, 'person', 0, ...
                'origin', c.origin, 'ncoordinates', 0);
            for trial = 1:10
                h = localRandomHyper(stream);
                % The explicit density assumes the person marginal is orthogonal to
                % centered facet contrasts. Compare its QR root to the plain-model map.
                U = localA6PersonUpper(d, h.factor, prior);
                C = localCellCovariance(layout, L, h, prior);
                np = size(U, 1);
                Cp = C(1:np, 1:np);
                report.personMarginal = max(report.personMarginal, norm(U' * U - Cp, 'fro') / norm(Cp, 'fro'));
                report.personCross = max(report.personCross, norm(C(np+1:end, 1:np), 'fro') / norm(Cp, 'fro'));
                eff = localUnpack(layout, randn(stream, layout.size, 1));
                K = localKeptFromPlainGrid(d, eff);
                report.ncoordinates = numel(localPackGrid(K));
                [eta, logsig] = localPredictorGrid(d, c, K);
                [eta0, logsig0] = localPredictorPlainGrid(d, eff);
                report.predictor = max([report.predictor; abs(eta - eta0); abs(logsig - logsig0)]);
                s = localSampledFromKept(d, c, K, h);
                Kback = localKeptFromSampled(d, c, s, h);
                report.roundtrip = max(report.roundtrip, max(abs(localPackGrid(Kback) - localPackGrid(K))));
                info = 20 * abs(randn(stream, 1, 2));
                [~, ~, S] = localPartial(zeros(1, 2), h.S.to, info);
                target = inv(inv(h.S.to) + diag(info));
                report.root = max(report.root, max(abs(S * S - target), [], 'all') / max(abs(target), [], 'all'));
                V = localPersonCovariance(d, h);
                Vinv = inv(V); Vinv = (Vinv + Vinv') / 2;
                Lp = localPersonFactor(Vinv, zeros(1, 2 * d.nocc));
                report.person = max(report.person, max(abs(inv(Lp * Lp') - V), [], 'all') / max(abs(V), [], 'all'));
            end
        end

        function [code, stan_data] = emit(tbl, sserrvar, extra)
            % Stan program text and Stan data exactly as production builds them,
            % obtained through the existing snapshot hook; no fit is launched.
            if nargin < 3, extra = {}; end
            file = [tempname '.stan']; datafile = [tempname '.mat'];
            previous = getenv('PSYRAT_EMIT_MODEL_FILE'); previousData = getenv('PSYRAT_EMIT_DATA_FILE');
            cleanup = onCleanup(@() localRestore(file, previous, datafile, previousData)); %#ok<NASGU>
            setenv('PSYRAT_EMIT_MODEL_FILE', file); setenv('PSYRAT_EMIT_DATA_FILE', datafile);
            args = {'data', tbl, 'family', 'gamma', 'dynrel', 2, 'diffest', 2, 'sserrvar', sserrvar, ...
                'chains', 1, 'warmup', 1, 'sampling', 1, 'seed', 20261116, 'showgui', 0, 'verbose', 1};
            try
                psyrat_computevarcomp(args{:}, extra{:});
                error('densityReference:emit', 'The snapshot hook did not stop the run.');
            catch err
                if ~strcmp(err.identifier, 'PsyRAT:emitModelOnly'), rethrow(err); end
            end
            code = fileread(file);
            captured = load(datafile, 'stan_data'); stan_data = captured.stan_data;
        end

        function code = recordedProgram(threaded)
            % The cell-coordinate program with which the recorded fits of
            % analyses 15 and 16 were made, plain or (THREADED true) with
            % within-chain threads. Production now samples the same model in
            % other coordinates (psyrat_gamma_trt_cellcoord) and gives it the
            % same data, so the data of EMIT serve this program too.
            name = 'cell_program.stan';
            if nargin > 0 && threaded, name = 'cell_program__threaded.stan'; end
            tests = fileparts(fileparts(mfilename('fullpath')));
            code = fileread(fullfile(tests, 'fixtures', 'gamma_difftrt', name));
        end

        function model = compile(code, cmdstan, builddir)
            % Write CODE to BUILDDIR/model.stan and build it with CmdStan. The
            % program text does not depend on the data, so one build serves
            % every design.
            assert(~isfolder(builddir), 'densityReference:workdir', 'Use a fresh build directory.');
            mkdir(builddir);
            model = fullfile(builddir, 'model');
            fid = fopen([model '.stan'], 'w'); fwrite(fid, code); fclose(fid);
            localRun(sprintf('cd "%s" && make "%s"', cmdstan, model));
        end

        function report = evaluate(model, stan_data, workdir, prior, seed, modelWithoutLikelihood)
            % Draw a few widely varying states from the built MODEL on STAN_DATA,
            % ask CmdStan for the log density at each, and compare with the dense
            % reference.
            %
            % OPTIONAL SIXTH ARGUMENT (three-piece mode, cell coordinates only;
            % a caller that passes five arguments gets exactly what it got
            % before): MODELWITHOUTLIKELIHOOD is a second built model, the
            % same program with its likelihood statement removed. CmdStan's
            % log density of that program is taken at the same draws (written
            % to lp_without_likelihood.csv), and the report gains the field
            % pieces (see localCompareCell), from which the caller compares
            % the density in three pieces.
            %   report.deviation   largest |difference - mean difference| over draws
            %   report.excess      largest ratio of |difference - median difference| to the
            %                      allowance 1e-9 + 1e-14 * cond at that draw (below 1 = identity holds)
            %   report.conditional largest ratio of the error of the reported conditional
            %                      coefficient moments to the same allowance (below 1 = they agree)
            %   report.condition   condition number of the reference covariance at each draw
            %   report.constant    the mean difference
            %   report.lp_range    range of CmdStan's log density over the draws
            %   report.ndraws, report.ncoordinates, report.sd_range (min and max of each SD block)
            %   report.recovery    largest error of the regenerated plain effects (see the class header)
            %   report.center      intercept prior centers the reference used
            assert(~isfolder(workdir), 'densityReference:workdir', 'Use a fresh work directory.');
            mkdir(workdir);
            datafile = fullfile(workdir, 'data.R');
            mstan.rdump(datafile, stan_data);
            d = PsyRATGammaDifftrtDensityReference.readDesign(datafile);
            localRun(sprintf(['cd "%s" && "%s" sample num_warmup=150 num_samples=40 save_warmup=1 ' ...
                'adapt delta=0.9 data file=data.R init=0.5 random seed=%d output file=draws.csv sig_figs=18'], workdir, model, seed));
            localRun(sprintf(['cd "%s" && "%s" log_prob constrained_params=draws.csv jacobian=0 ' ...
                'data file=data.R output file=lp.csv sig_figs=18'], workdir, model));
            [names, x] = localReadCsv(fullfile(workdir, 'draws.csv'));
            [lpn, lpx] = localReadCsv(fullfile(workdir, 'lp.csv'));
            lp = lpx(:, strcmp(lpn, 'lp__'));
            assert(numel(lp) == size(x, 1), 'densityReference:rows', 'log_prob returned %d rows for %d draws.', numel(lp), size(x, 1));
            if nargin < 6
                report = PsyRATGammaDifftrtDensityReference.compare(d, names, x, lp, prior);
                return
            end
            % Three-piece mode: the same command on the program without its
            % likelihood statement, at the same draws and data.
            localRun(sprintf(['cd "%s" && "%s" log_prob constrained_params=draws.csv jacobian=0 ' ...
                'data file=data.R output file=lp_without_likelihood.csv sig_figs=18'], workdir, modelWithoutLikelihood));
            lpNone = localLogProb(fullfile(workdir, 'lp_without_likelihood.csv'));
            assert(numel(lpNone) == size(x, 1), 'densityReference:rows', ...
                'log_prob of the program without its likelihood returned %d rows for %d draws.', numel(lpNone), size(x, 1));
            report = PsyRATGammaDifftrtDensityReference.compare(d, names, x, lp, prior, ...
                struct('lp_without_likelihood', lpNone, 'log_shift', 0));
        end

        function sampleDensityChain(model, workdir, datafile, outputfile, seed)
            % One diagnostic chain, with the legacy A1/A6 warmup and
            % sampling schedule. A6 seals its constructed rows before this.
            localRun(sprintf(['cd "%s" && "%s" sample num_warmup=150 num_samples=40 save_warmup=1 ' ...
                'adapt delta=0.9 data file="%s" init=0.5 random seed=%d output file="%s" sig_figs=18'], ...
                workdir, model, datafile, seed, outputfile));
        end

        function pick = trajectoryRows(nRows)
            % Select positions once, including those in saved warmup.
            pick = unique(round(linspace(21, nRows, 60)));
        end

        function scale = cellSdStartScales(d, prior)
            % Translate actual SDs into the production parameterization.
            % Reproduce its transformed-data count reductions for transport.
            % The dense covariance and predictor retain their own isometries.
            k = prior.information;
            cellsPO = accumarray([d.p d.o d.e],1,[d.nsub d.nocc 2]);
            cellsOT = accumarray([d.t d.o d.e],1,[d.ntrl d.nocc 2]);
            totals = reshape(sum(cellsPO,[1 2]),1,[]);
            observed = reshape(sum(cellsPO > 0,[1 2]),1,[]);
            start = @(info) 0.1 * (1 ./ sqrt(info));     % Stan: 0.1 * inv_sqrt(info)
            scale.id = min(prior.sd.id.scale,[start(k*totals/d.nsub) 0.1 0.1]);
            scale.oid = min(prior.sd.oid.scale,start(k*totals./observed));
            scale.occ = prior.sd.occ.scale;
            scale.trl = min(prior.sd.trl.scale,start(localFacetMeanInformation(d.t,d.e,d.ntrl,k)));
            scale.tid = min(prior.sd.tid.scale,start(localFacetMeanInformation(d.tid,d.e,d.ntid,k)));
            trialSquared = localSquaredIsometry(d.ntrl);
            occasionSquared = localSquaredIsometry(d.nocc);
            information = zeros(1,2);
            for e = 1:2
                info = k * ((trialSquared' * cellsOT(:,:,e)) * occasionSquared);
                information(e) = mean(info(:));
            end
            scale.to = min(prior.sd.to.scale,start(information));
        end

        function condition = cellConditions(d, names, x, prior)
            % Check the constructed panel before any native density replay.
            % The covariance uses the design and hyperparameters only.
            col = containers.Map(names, 1:numel(names));
            layout = localLayoutGrid(d);
            L = localLinearMapGrid(d, layout);
            blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'};
            dims = [4 2 2 2 2 2];
            condition = nan(size(x,1),1);
            for r = 1:size(x,1)
                row = x(r,:);
                h = localHyper(@(name) row(col(name)), blocks, dims, prior);
                C = localCellCovariance(layout, L, h, prior);
                if all(isfinite(C),'all')
                    condition(r) = cond(C);
                end
            end
        end

        function [names, x] = readDraws(file)
            % Column names and numeric rows of a CmdStan CSV (comment lines
            % skipped), with the reader that evaluate() uses.
            [names, x] = localReadCsv(file);
        end

        function report = modelBlockLikelihood(workdir, reduced)
            % The likelihood term of the model block at the draws that
            % evaluate() wrote to WORKDIR, against the joint log likelihood
            % that the fitted program saved with those draws.
            %
            % REDUCED holds built programs (the paths that compile returns)
            % that differ from the fitted program in the likelihood statement
            % of the model block and nowhere else:
            %   reduced.none     the statement removed
            %   reduced.event1   the statement restricted to the rows of event 1
            %   reduced.event2   the statement restricted to the rows of event 2
            % Every other term of the log density (the priors, the Jacobians,
            % the collapsed Gaussian density) is then the same in the four
            % programs. At one draw and with the same Jacobian setting,
            %   lp(fitted)  - lp(none)   is the likelihood of all scores, and
            %   lp(event e) - lp(none)   the likelihood of the scores of event e,
            % as the model block adds them to target, evaluated by CmdStan
            % itself. The log densities come from the command that evaluate()
            % uses (method log_prob, jacobian=0, 18 significant digits), at
            % every draw of WORKDIR/draws.csv; the fitted program's values are
            % the ones evaluate() wrote to WORKDIR/lp.csv.
            %
            % Precision. log_prob maps each constrained draw to the
            % unconstrained space and back, which can move a parameter by a
            % few units in the last place; the saved outputs were computed at
            % the draw as sampled. The model block also evaluates on autodiff
            % variables and in a vectorized or sliced call, the generated
            % quantities on doubles row by row. Each difference above is also
            % the difference of two log densities that are larger than the
            % likelihood. These effects are rounding, not modeling, and are
            % covered by the tolerance of the caller
            % (PsyRATGammaDifftrtCellCoordChecks).
            %
            % Every row of draws.csv is used, warmup draws included. A
            % non-finite value is not dropped: it propagates as NaN or Inf into
            % report.error (and into report.exact, whose maximum includes NaN),
            % and its row is listed in report.nonfinite for the caller to fail
            % on.
            %
            %   report.model     ndraws x 3: [total, event 1, event 2] from the model block
            %   report.saved     ndraws x 3: joint_log_lik, joint_log_lik_event[1], joint_log_lik_event[2]
            %   report.error     ndraws x 3: |saved - model|
            %   report.split     ndraws x 1: |model event 1 + model event 2 - model total|.
            %                    A check of the reduced programs themselves: the two
            %                    event selections must cover every row exactly once.
            %   report.exact     largest |joint_log_lik - (event 1 + event 2)| of the
            %                    saved values; the program forms the total as that
            %                    sum, and the draws carry 18 significant digits, so
            %                    it is zero exactly
            %   report.nonfinite rows of draws.csv (1 = first draw, warmup
            %                    included) at which a saved value or one of the four
            %                    log densities is not finite; empty when all are
            %   report.nfinite   number of rows at which all seven values are finite
            %   report.ndraws
            for file = {'draws.csv', 'lp.csv', 'data.R'}
                assert(isfile(fullfile(workdir, file{1})), 'densityReference:workdir', ...
                    'Run evaluate() in %s first: %s is missing.', workdir, file{1});
            end
            [names, x] = localReadCsv(fullfile(workdir, 'draws.csv'));
            columns = {'joint_log_lik', 'joint_log_lik_event.1', 'joint_log_lik_event.2'};
            saved = zeros(size(x, 1), 3);
            for k = 1:3
                at = strcmp(names, columns{k});
                assert(nnz(at) == 1, 'densityReference:joint', 'The draws have no single column %s.', columns{k});
                saved(:, k) = x(:, at);
            end
            lp = struct('fitted', localLogProb(fullfile(workdir, 'lp.csv')));
            for field = {'none', 'event1', 'event2'}
                output = sprintf('lp_%s.csv', field{1});
                localRun(sprintf(['cd "%s" && "%s" log_prob constrained_params=draws.csv jacobian=0 ' ...
                    'data file=data.R output file=%s sig_figs=18'], workdir, reduced.(field{1}), output));
                lp.(field{1}) = localLogProb(fullfile(workdir, output));
            end
            for field = fieldnames(lp)'
                assert(numel(lp.(field{1})) == size(x, 1), 'densityReference:rows', ...
                    'log_prob (%s) returned %d rows for %d draws.', field{1}, numel(lp.(field{1})), size(x, 1));
            end
            model = [lp.fitted - lp.none, lp.event1 - lp.none, lp.event2 - lp.none];
            finite = all(isfinite([saved, lp.fitted, lp.none, lp.event1, lp.event2]), 2);
            report = struct('model', model, 'saved', saved, 'error', abs(saved - model), ...
                'split', abs(model(:, 2) + model(:, 3) - model(:, 1)), ...
                'exact', max(abs(saved(:, 1) - (saved(:, 2) + saved(:, 3))), [], 'includenan'), ...
                'nonfinite', find(~finite), 'nfinite', nnz(finite), 'ndraws', size(x, 1));
        end

        function report = regenerated(model, stan_data, workdir, prior, seed, ndraws, sdTarget)
            % Repeated draws of the generated quantities of a cell-coordinate
            % MODEL at ONE fixed state of its sampled coordinates, against the
            % Gaussian conditional distribution of the plain effects given the
            % kept coordinates.
            %
            % The state is the last draw of a short run. CmdStan's fixed_param
            % sampler, started at that state, leaves the parameters where they
            % are and evaluates generated quantities with fresh random numbers
            % at every iteration. The plain effects compared are the
            % coefficients B, the person effects r_id (all four columns) and
            % the occasion effects r_occ.
            %
            % SDTARGET (optional) sets the SDs of the state: a struct with any
            % of the fields id, trl, occ, tid, oid, to, each a vector of SDs
            % for that block. The conditional distribution must hold at every
            % parameter value, so the state need not be a posterior draw; SDs
            % of comparable size make every term of the regenerated splits
            % matter, which a short run on a small design does not ensure.
            %   report.mean_z   largest |sample mean - reference mean| in units of its
            %                   standard error, sd / sqrt(n)
            %   report.cov_z    largest |sample covariance - reference covariance| in units
            %                   of its standard error, sqrt((s_ii*s_jj + s_ij^2) / (n - 1))
            %   report.worst_mean, report.worst_cov   the entries at which those occur
            %   report.smallest_sd  smallest reference SD among the compared quantities.
            %                   Every one of them must vary between draws: none is a
            %                   function of the state alone, and a standard error near
            %                   the precision of the written draws would make the
            %                   comparison meaningless. The caller requires it to be
            %                   well above that precision.
            %   report.state    largest change of a sampled coordinate between the state
            %                   and the repeated draws (the parameters must not move)
            %   report.ndraws, report.nquantities, report.sd (the SD blocks at the state)
            if nargin < 7, sdTarget = []; end
            [d, prior, names, row, sampled] = localRepeatedState(model, stan_data, workdir, prior, seed, sdTarget);
            col = containers.Map(names, 1:numel(names));
            get = @(name) row(col(name));
            localRun(sprintf(['cd "%s" && "%s" sample algorithm=fixed_param num_warmup=0 num_samples=%d ' ...
                'data file=data.R init=init.json random seed=%d output file=repeat.csv sig_figs=10'], ...
                workdir, model, ndraws, seed + 1));
            [rnames, rx] = localReadCsv(fullfile(workdir, 'repeat.csv'));
            assert(size(rx, 1) == ndraws, 'densityReference:rows', 'Expected %d repeated draws, read %d.', ndraws, size(rx, 1));
            rcol = containers.Map(rnames, 1:numel(rnames));
            % The parameters must not have moved: every sampled coordinate of
            % every repeated draw equals the state (to the precision written).
            moved = localStateMoved(rnames, rx, col, row, sampled);

            % The reference, and the program's draws of the same plain effects
            % in the same order.
            law = localConditionalLaw(d, prior, get);
            [ix, at, label] = localRegeneratedColumns(rcol, law.layout);
            draws = rx(:, at);
            refMean = law.mean(ix); refCov = law.cov(ix, ix);
            n = size(draws, 1);
            m = mean(draws, 1)'; S = cov(draws);
            v = diag(refCov);
            zMean = (m - refMean) ./ sqrt(v / n);
            se = sqrt((v * v' + refCov.^2) / (n - 1));
            zCov = (S - refCov) ./ se;
            [meanZ, im] = max(abs(zMean));
            [covZ, ic] = max(abs(zCov(:)));
            [i1, i2] = ind2sub(size(zCov), ic);
            report = struct('mean_z', meanZ, 'cov_z', covZ, 'worst_mean', label{im}, ...
                'worst_cov', [label{i1} ' x ' label{i2}], 'smallest_sd', sqrt(min(v)), 'state', moved, ...
                'ndraws', n, 'nquantities', numel(ix), 'sd', law.h.sd);
        end

        function report = regeneratedMap(model, recorder, stan_data, workdir, prior, seed, ndraws, target)
            % The comparison of regenerated(...) on the same random numbers,
            % without Monte Carlo error.
            %
            % At one state of the sampled coordinates, every regenerated effect
            % is a linear function of the standard normal numbers z that the
            % generated quantities draw, plus a constant: effect = m + A*z. Its
            % conditional mean is therefore m and its conditional covariance
            % A*A', exactly. RECORDER is a second build of the same program that
            % also saves z (see recordInnovations). NDRAWS repeated draws, a few
            % times as many as there are numbers in z, determine m and A by
            % solving linear equations, and m and A*A' are compared with dense
            % Gaussian conditioning. An error of the program is seen at full
            % size at any state, where regenerated(...) must tell it from the
            % scatter of a finite number of draws.
            %
            % MODEL, the program itself, runs from the same state with the same
            % seed. Saving z must not change a single value (report.same).
            %
            % TARGET (optional) as in regenerated(...); the field cor_id sets
            % the correlation matrix of the four person effects.
            %   report.same     largest difference between the two builds on the same draws
            %   report.linear   largest error of m + A*z as a prediction of the draws. It
            %                   is at rounding level only if z holds all the randomness
            %                   there is and enters linearly.
            %   report.error    largest absolute error of m and of A*A'
            %   report.excess   the same in units of the allowance of this class,
            %                   1e-9 + 1e-14 * condition number of the reference covariance
            %   report.worst    the entry at which it occurs
            %   report.state, report.nquantities, report.sd   as in regenerated(...)
            %   report.draws, report.innovation   the repeated draws and their z
            %   report.label, report.h   names of the effects; covariances at the state
            if nargin < 8, target = []; end
            [d, prior, names, row, sampled] = localRepeatedState(model, stan_data, workdir, prior, seed, target);
            col = containers.Map(names, 1:numel(names));
            get = @(name) row(col(name));
            builds = {model, 'plain.csv'; recorder, 'recorded.csv'}; x = cell(1, 2); header = cell(1, 2);
            for k = 1:2
                localRun(sprintf(['cd "%s" && "%s" sample algorithm=fixed_param num_warmup=0 num_samples=%d ' ...
                    'data file=data.R init=init.json random seed=%d output file=%s sig_figs=18'], ...
                    workdir, builds{k, 1}, ndraws, seed + 1, builds{k, 2}));
                [header{k}, x{k}] = localReadCsv(fullfile(workdir, builds{k, 2}));
                assert(size(x{k}, 1) == ndraws, 'densityReference:rows', 'Expected %d repeated draws, read %d.', ndraws, size(x{k}, 1));
            end
            isNumber = strncmp(header{2}, 'innovation.', 11);
            expected = 4 * d.ncoef + 6 + 6 * d.nsub + 6 * (d.nocc - 1);
            assert(nnz(isNumber) == expected && ndraws >= 3 * expected, 'densityReference:innovations', ...
                '%d recorded numbers (expected %d) in %d draws.', nnz(isNumber), expected, ndraws);

            law = localConditionalLaw(d, prior, get);
            [ix, at, label] = localRegeneratedColumns(containers.Map(header{2}, 1:numel(header{2})), law.layout);
            [~, atPlain] = localRegeneratedColumns(containers.Map(header{1}, 1:numel(header{1})), law.layout);
            draws = x{2}(:, at); innovation = x{2}(:, isNumber);
            design = [ones(ndraws, 1) innovation];
            solution = design \ draws;
            meanError = abs(solution(1, :)' - law.mean(ix));
            A = solution(2:end, :)';
            covError = abs(A * A' - law.cov(ix, ix));
            [worstMean, im] = max(meanError); [worstCov, ic] = max(covError(:));
            worst = sprintf('mean of %s', label{im});
            if worstCov > worstMean
                [i1, i2] = ind2sub(size(covError), ic); worst = sprintf('covariance of %s and %s', label{i1}, label{i2});
            end
            allowance = 1e-9 + 1e-14 * law.condition;
            report = struct('same', max(abs(x{1}(:, atPlain) - draws), [], 'all', 'includenan'), ...
                'linear', max(abs(design * solution - draws), [], 'all', 'includenan'), ...
                'error', max([meanError; covError(:)], [], 'includenan'), ...
                'excess', max([meanError; covError(:)], [], 'includenan') / allowance, 'worst', worst, ...
                'state', localStateMoved(header{2}, x{2}, col, row, sampled), 'ndraws', ndraws, 'nquantities', numel(ix), ...
                'sd', law.h.sd, 'draws', draws, 'innovation', innovation, 'label', {label}, 'h', law.h, 'condition', law.condition);
        end

        function text = recordInnovations(code)
            % CODE, the program of the recorded fits, that also saves the
            % standard normal numbers its generated quantities draw, as the
            % vector innovation. Lines are added and none is changed: a
            % declaration, and one assignment after each group of draws, before
            % the numbers are scaled. Every added line ends with the mark
            % "// recorded for the test", so that deleting those lines returns
            % CODE. The program must draw random numbers in the six statements
            % known here and nowhere else.
            mark = '  // recorded for the test';
            draws = {'for (j in 1:(DCOEF+6)) eta[j]=normal_rng(0,1);', '    for (j in 1:4) effect[j]=normal_rng(0,1);', ...
                '    for (j in 1:2) interaction_mean[j]=normal_rng(0,1);', '      effect[j]=normal_rng(0,1);', ...
                '      po_column[j]=normal_rng(0,1);', '      to_column[j]=normal_rng(0,1);'};
            lines = strsplit(code, newline, 'CollapseDelimiters', false);
            isOne = @(line) nnz(strcmp(lines, line)) == 1;
            assert(numel(strfind(code, '_rng(')) == numel(draws) && all(cellfun(isOne, draws)), ...
                'densityReference:innovations', 'The program does not draw its random numbers in the six known statements.');
            % Each addition goes in front of the first statement that uses the numbers.
            added = {'generated quantities {', 'vector[DCOEF+6+6*NSUB+6*(NOCC-1)] innovation;', 'after'; ...
                'z=z_mean+Q2*eta;', 'innovation[1:(DCOEF+6)]=eta;', 'before'; ...
                '    effect=effect_L*effect;', ...
                '    innovation[(DCOEF+6+6*(p-1)+1):(DCOEF+6+6*p)]=append_row(effect,interaction_mean);', 'before'; ...
                '    effect=occasion_L*effect;', ...
                ['    innovation[(DCOEF+6+6*NSUB+6*(i-1)+1):(DCOEF+6+6*NSUB+6*i)]=' ...
                'append_row(append_row(effect,po_column),to_column);'], 'before'};
            for k = 1:size(added, 1)
                at = find(strcmp(lines, added{k, 1}));
                assert(isscalar(at), 'densityReference:innovations', 'The line must occur exactly once: %s', added{k, 1});
                at = at - strcmp(added{k, 3}, 'before');
                lines = [lines(1:at) {[added{k, 2} mark]} lines(at + 1:end)];
            end
            text = strjoin(lines, newline);
        end


        function report = compare(d, names, x, lp, prior, pieces, rowIds)
            % The comparison itself, separated so that it can be tested on saved
            % draws without CmdStan.
            %
            % OPTIONAL SIXTH ARGUMENT (three-piece mode, cell coordinates only;
            % with five arguments nothing changes): PIECES is a struct with
            %   lp_without_likelihood   CmdStan's log density of the program
            %                           without its likelihood statement, one
            %                           value per row of X
            %   log_shift               0, or k ln 10 when LP and
            %                           lp_without_likelihood were evaluated
            %                           on scores multiplied by 10^k with
            %                           both intercept centers moved by
            %                           k ln 10 (A6 part (ii)): the sizes of
            %                           the sums that the program then forms
            %                           are computed for those scores
            % The report then holds the field pieces (see localCompareCell).
            % A6 supplies one sealed ID per row in ROWIDS. In that branch
            % every row is evaluated in the supplied order.
            if nargin < 6, pieces = []; end
            if nargin < 7, rowIds = {}; end
            if isfield(prior, 'coordinates') && strcmp(prior.coordinates, 'cell')
                report = localCompareCell(d, names, x, lp, prior, pieces, rowIds);
                return;
            end
            assert(isempty(rowIds), 'densityReference:rows', 'Explicit replay requires cell coordinates.');
            assert(isempty(pieces), 'densityReference:pieces', 'The three-piece comparison exists for cell coordinates only.');
            col = containers.Map(names, 1:numel(names));
            if isempty(prior.center)
                assert(~isempty(d.center), 'densityReference:center', 'The data file carries no intercept prior centers.');
                prior.center = d.center;
            end
            layout = localLayout(d);
            L = localLinearMap(d, layout);
            info = localInformation(d, prior.information);
            priorMean = localPriorMean(layout, prior);
            meanK = L * priorMean;
            ixB = layout.B(:);                                      % vec(B): level within column, as the program stacks it
            pick = PsyRATGammaDifftrtDensityReference.trajectoryRows(size(x, 1));
            diffs = zeros(numel(pick), 1); sdlo = inf(1, 6); sdhi = -inf(1, 6); recovery = 0;
            condition = zeros(numel(pick), 1); conditionalError = zeros(numel(pick), 1);
            blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
            for a = 1:numel(pick)
                row = x(pick(a), :);
                get = @(name) row(col(name));
                [h, lpHyper] = localHyper(get, blocks, dims, prior);
                for b = 1:6
                    sdlo(b) = min(sdlo(b), min(h.sd.(blocks{b}))); sdhi(b) = max(sdhi(b), max(h.sd.(blocks{b})));
                end
                K = localKeptFromDraw(d, get);
                recovery = max(recovery, localRecoveryError(d, get, K));
                Sigma = localCovariance(layout, h, prior);
                C = L * Sigma * L';
                C = (C + C') / 2;
                condition(a) = cond(C);
                R = chol(C, 'lower');
                z = R \ (localPack(K) - meanK);
                % Conditional moments of the coefficients given the sampled
                % coordinates, by dense Gaussian conditioning, against the two
                % generated quantities that report them.
                W = R \ (L * Sigma(:, ixB));
                refMean = priorMean(ixB) + W' * z;
                refCov = Sigma(ixB, ixB) - W' * W;
                nb = numel(ixB);
                progMean = arrayfun(@(k) get(sprintf('coefficient_conditional_mean.%d', k)), (1:nb)');
                progCov = zeros(nb);
                for i = 1:nb
                    for j = 1:nb
                        progCov(i, j) = get(sprintf('coefficient_conditional_covariance.%d.%d', i, j));
                    end
                end
                conditionalError(a) = localLargest([abs(progMean - refMean); abs(progCov(:) - refCov(:))]);
                lpGauss = -0.5 * (z' * z) - sum(log(diag(R))) - 0.5 * numel(z) * log(2 * pi);
                lpJac = 0;
                pairs = {'H_trl', h.S.trl; 'H_occ', h.S.occ; 'H_tid', h.S.tid; 'H_po', h.S.oid; 'H_ot', h.S.to};
                for b = 1:size(pairs, 1)
                    c = info.(pairs{b, 1});
                    for r = 1:size(c, 1)
                        lpJac = lpJac - 0.5 * sum(log(eig(inv(pairs{b, 2}) + diag(c(r, :)))));
                    end
                end
                [eta, logsig] = localPredictor(d, K);
                diffs(a) = lp(pick(a)) - (lpGauss + lpJac + localGammaLogLik(d.meas, eta, logsig) + lpHyper);
            end
            allowance = 1e-9 + 1e-14 * condition;
            report = struct('deviation', max(abs(diffs - mean(diffs))), 'constant', mean(diffs), ...
                'excess', max(abs(diffs - median(diffs)) ./ allowance), ...
                'conditional', max(conditionalError ./ allowance), 'conditional_error', max(conditionalError), ...
                'lp_range', max(lp(pick)) - min(lp(pick)), 'ndraws', numel(pick), 'ncoordinates', size(L, 1), ...
                'sd_range', [sdlo; sdhi], 'differences', diffs, 'recovery', recovery, 'center', prior.center, ...
                'condition', condition, 'rows', pick(:));
        end

        function d = readDesign(datafile)
            % The design as CmdStan sees it: parsed from the R dump, so that every
            % number carries the precision the fit would have used.
            txt = fileread(datafile);
            num = @(name) localDumpValues(txt, name);
            d = struct();
            for f = {'NOBS', 'KDIM', 'NSUB', 'NTRL', 'NOCC', 'NTID', 'NOID', 'NTO'}
                v = num(f{1}); d.(lower(f{1})) = v(1);
            end
            d.meas = num('meas'); d.p = num('ID'); d.o = num('OCC'); d.t = num('TRL');
            d.tid = num('TID'); d.oid = num('OID'); d.to = num('TO');
            m1 = num('meas1'); m2 = num('meas2');
            assert(all((m1 == 1 & m2 == 0) | (m1 == 0 & m2 == 1)), 'densityReference:events', 'Event indicators are not one-hot.');
            d.e = 1 + (m2 == 1);
            xdim = reshape(num('Xdim_vec'), d.nobs, d.kdim);
            d.ncoef = 2 + 2 * (d.kdim ~= 2);
            % Data-derived intercept prior centers, when the data carry them.
            d.center = [];
            if ~isempty(regexp(txt, '(?m)^\s*"?mu_prior_center"?\s*<-', 'once'))
                d.center = [num('mu_prior_center')' num('log_sigma_prior_center')'];
                assert(numel(d.center) == 4, 'densityReference:center', 'Expected two centers per submodel.');
            end
            d.xp = ones(d.nsub, d.ncoef);
            for p = 1:d.nsub
                n1 = find(d.p == p & d.e == 1, 1); n2 = find(d.p == p & d.e == 2, 1);
                assert(~isempty(n1) && ~isempty(n2), 'densityReference:events', 'A person lacks one event.');
                for j = 1:(d.ncoef - 1)
                    assert(xdim(n1, 2 * j - 1) == xdim(n2, 2 * j), 'densityReference:moderator', 'Moderator differs between events.');
                    d.xp(p, j + 1) = xdim(n1, 2 * j - 1);
                end
            end
        end
    end
end

%======================================================================================
% local functions
%======================================================================================
function localRestore(file, previous, datafile, previousData)
setenv('PSYRAT_EMIT_MODEL_FILE', previous); setenv('PSYRAT_EMIT_DATA_FILE', previousData);
if isfile(datafile), delete(datafile); end
if isfile(file), delete(file); end
end

function localRun(command)
[status, output] = system(command);
if status ~= 0
    tail = output(max(1, end - 1500):end);
    error('densityReference:command', 'Command failed (%d): %s\n%s', status, command, tail);
end
end

function [d, prior, names, row, sampled] = localRepeatedState(model, stan_data, workdir, prior, seed, target)
% The state of a check on repeated draws: the last draw of a short run of MODEL,
% with the SDs (and the person correlations) named in TARGET set to given values.
% Writes data.R and init.json to WORKDIR. NAMES and ROW hold the saved values of
% the state, SAMPLED the names of the sampled coordinates.
assert(isfield(prior, 'coordinates') && strcmp(prior.coordinates, 'cell'), ...
    'densityReference:regenerated', 'The repeated-draw check is written for cell-coordinate programs.');
assert(~isfolder(workdir), 'densityReference:workdir', 'Use a fresh work directory.');
mkdir(workdir);
datafile = fullfile(workdir, 'data.R');
mstan.rdump(datafile, stan_data);
d = PsyRATGammaDifftrtDensityReference.readDesign(datafile);
if isempty(prior.center)
    assert(~isempty(d.center), 'densityReference:center', 'The data file carries no intercept prior centers.');
    prior.center = d.center;
end
localRun(sprintf(['cd "%s" && "%s" sample num_warmup=150 num_samples=1 ' ...
    'adapt delta=0.9 data file=data.R init=0.5 random seed=%d output file=state.csv sig_figs=18'], workdir, model, seed));
[names, x] = localReadCsv(fullfile(workdir, 'state.csv'));
row = x(end, :);
col = containers.Map(names, 1:numel(names));
if ~isempty(target)
    % Every SD is a fixed start scale times its sampled unit
    % parameter; the ratio of the two saved values gives the scale.
    for field = setdiff(fieldnames(target), 'cor_id', 'stable')'
        wanted = target.(field{1});
        for i = 1:numel(wanted)
            sdAt = col(sprintf('sd_%s.%d', field{1}, i)); unitAt = col(sprintf('sd_%s_unit.%d', field{1}, i));
            row(unitAt) = wanted(i) * row(unitAt) / row(sdAt);
            row(sdAt) = wanted(i);
        end
    end
    if isfield(target, 'cor_id')
        factor = chol(target.cor_id, 'lower');
        for i = 1:4
            for j = 1:4, row(col(sprintf('L_id.%d.%d', i, j))) = factor(i, j); end
        end
    end
end
sampled = {'u_po1', 'u_po2', 'S_dev', 'sd_id_unit', 'L_id', 'sd_trl_unit', 'w_trl', 'L_trl', ...
    'sd_occ_unit', 'L_occ', 'sd_tid_unit', 'w_tid', 'L_tid', 'sd_oid_unit', 'L_oid', 'sd_to_unit', 'w_to', 'L_to'};
localWriteInit(fullfile(workdir, 'init.json'), names, row, sampled);
end

function moved = localStateMoved(rnames, rx, col, row, sampled)
% Largest relative change of a sampled coordinate between the state and the
% repeated draws RX.
isSampled = false(1, numel(rnames));
for k = 1:numel(sampled)
    isSampled = isSampled | strncmp(rnames, [sampled{k} '.'], numel(sampled{k}) + 1);
end
stateCols = cellfun(@(n) col(n), rnames(isSampled));
moved = max(abs(rx(:, isSampled) - row(stateCols)) ./ max(1, abs(row(stateCols))), [], 'all');
end

function law = localConditionalLaw(d, prior, get)
% Reference: conditional distribution of the plain effects given the
% kept coordinates, on the full-grid layout.
grab = @(name, n, k) cell2mat(arrayfun(@(i) arrayfun(@(j) get(sprintf('%s.%d.%d', name, i, j)), 1:k), (1:n)', 'UniformOutput', false));
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
h = localHyper(get, blocks, dims, prior);
c = localCellConstants(d, prior);
layout = localLayoutGrid(d);
L = localLinearMapGrid(d, layout);
priorMean = localPriorMean(layout, prior);
s = struct('u', cat(3, grab('u_po1', d.nsub, d.nocc), grab('u_po2', d.nsub, d.nocc)), ...
    'S_dev', grab('S_dev', d.nsub, 2), 'w_trl', grab('w_trl', d.ntrl - 1, 2), ...
    'w_tid', grab('w_tid', d.ntid - 1, 2), 'w_to', grab('w_to', (d.ntrl - 1) * (d.nocc - 1), 2));
K = localKeptFromSampled(d, c, s, h);
Sigma = localCovariance(layout, h, prior);
C = L * Sigma * L'; C = (C + C') / 2;
R = chol(C, 'lower');
z = R \ (localPackGrid(K) - L * priorMean);
G = R \ (L * Sigma);
condMean = priorMean + G' * z;
condCov = Sigma - G' * G; condCov = (condCov + condCov') / 2;
law = struct('mean', condMean, 'cov', condCov, 'layout', layout, 'h', h, 'condition', cond(C));
end

function [ix, at, label] = localRegeneratedColumns(rcol, layout)
% The regenerated plain effects that a program saves: their places IX in the
% effect vector, their columns AT in the draws, and their names.
what = {'B', layout.B; 'r_id', layout.r; 'r_occ', layout.O};
ix = []; at = []; label = {};
for b = 1:size(what, 1)
    index = what{b, 2};
    for j = 1:size(index, 2)
        for i = 1:size(index, 1)
            name = sprintf('%s.%d.%d', what{b, 1}, i, j);
            ix(end + 1, 1) = index(i, j); %#ok<AGROW>
            at(end + 1) = rcol(name); %#ok<AGROW>
            label{end + 1} = name; %#ok<AGROW>
        end
    end
end
end

function [names, x] = localReadCsv(file)
% Header names and numeric rows of a CmdStan CSV; comment lines are skipped.
fid = fopen(file, 'r'); assert(fid > 0, 'densityReference:csv', 'Cannot open %s.', file);
closer = onCleanup(@() fclose(fid));
line = fgetl(fid);
while ischar(line) && (isempty(line) || line(1) == '#'), line = fgetl(fid); end
names = strsplit(strtrim(line), ',');
data = textscan(fid, repmat('%f', 1, numel(names)), 'Delimiter', ',', 'CommentStyle', '#', 'CollectOutput', true);
x = data{1};
end

function lp = localLogProb(file)
% The lp__ column of the output of CmdStan's log_prob method.
[names, x] = localReadCsv(file);
at = strcmp(names, 'lp__');
assert(nnz(at) == 1, 'densityReference:csv', 'No single lp__ column in %s.', file);
lp = x(:, at);
end

function localWriteInit(file, names, row, variables)
% Initial values for CmdStan in JSON: the listed VARIABLES of one CSV row (NAMES
% are its column names), written with 17 significant digits. A variable with one
% index is a vector, with two a matrix (an array of rows).
fid = fopen(file, 'w'); assert(fid > 0, 'densityReference:init', 'Cannot write %s.', file);
closer = onCleanup(@() fclose(fid));
number = @(v) strjoin(arrayfun(@(a) sprintf('%.17g', a), v, 'UniformOutput', false), ',');
fprintf(fid, '{\n');
for k = 1:numel(variables)
    hit = find(strncmp(names, [variables{k} '.'], numel(variables{k}) + 1));
    assert(~isempty(hit), 'densityReference:init', 'The draws have no variable %s.', variables{k});
    index = cellfun(@(n) sscanf(n(numel(variables{k}) + 2:end), '%d.')', names(hit), 'UniformOutput', false);
    index = vertcat(index{:});
    if size(index, 2) == 1
        value = zeros(max(index), 1); value(index) = row(hit);
        text = ['[' number(value') ']'];
    else
        value = zeros(max(index, [], 1)); value(sub2ind(size(value), index(:, 1), index(:, 2))) = row(hit);
        rows = arrayfun(@(i) ['[' number(value(i, :)) ']'], 1:size(value, 1), 'UniformOutput', false);
        text = ['[' strjoin(rows, ',') ']'];
    end
    separator = ','; if k == numel(variables), separator = ''; end
    fprintf(fid, '"%s": %s%s\n', variables{k}, text, separator);
end
fprintf(fid, '}\n');
end

function v = localDumpValues(txt, name)
% Numeric values of one variable of an R dump ("name <- value" or "name <- c(...)",
% possibly wrapped in structure(...)), as a column.
tok = regexp(txt, ['(?m)^\s*"?' name '"?\s*<-\s*(?:structure\()?c\(([^)]*)\)'], 'tokens', 'once');
if isempty(tok)
    tok = regexp(txt, ['(?m)^\s*"?' name '"?\s*<-\s*([-+0-9.eE]+)'], 'tokens', 'once');
end
assert(~isempty(tok), 'densityReference:dump', 'The data file has no variable %s.', name);
v = sscanf(strrep(tok{1}, sprintf('\n'), ' '), '%f,');
end

function information = localFacetMeanInformation(index, event, n, k)
% The three groups of weights in Stan's facet_information. At 1,200 TID
% levels, a dense dot product can accumulate enough small terms to move
% the calculated coordinate scale outside the SD readback tolerance.
counts = accumarray([index event],1,[n 2]);
countsFirst = counts(1:end-1,:);
a = 1/(n+sqrt(n));
diagonal = 1-a;
other = sum(countsFirst,1)-countsFirst;
values = k * (diagonal*diagonal*countsFirst + a*a*other + counts(end,:)/n);
information = mean(values,1);
end

function V = localSquaredIsometry(n)
% Stan's grid_information uses exactly 1/n in the final row.
a = 1/(n+sqrt(n));
V = repmat(a*a,n,n-1);
diagonal = 1-a;
V(1:n+1:end) = diagonal*diagonal;
V(end,:) = 1/n;
end

function V = localIsometry(n)
% Columns form an isometry onto the zero-sum subspace: n x (n-1).
a = 1 / (n + sqrt(n));
V = [eye(n - 1) - a; -ones(1, n - 1) / sqrt(n)];
end

function layout = localLayout(d)
% Index bookkeeping of the plain effect vector theta. Each block is stored with
% its event (or column) index innermost, so that one level's values are adjacent.
names = {'B', 'r', 'O', 'T', 'PT', 'PO', 'OT'};
levels = [d.ncoef, d.nsub, d.nocc, d.ntrl, d.ntid, d.noid, d.nto];
width = [4 4 2 2 2 2 2];
layout = struct('size', 0); k = 0;
for b = 1:numel(names)
    layout.(names{b}) = reshape(k + (1:levels(b) * width(b)), width(b), levels(b))';   % level x column
    k = k + levels(b) * width(b);
end
layout.size = k;
end

function m = localPriorMean(layout, prior)
m = zeros(layout.size, 1);
m(layout.B(1, :)) = prior.center;
end

function C = localCovariance(layout, h, prior)
% Block-diagonal covariance of theta for the hyperparameters of one draw.
C = zeros(layout.size);
sd = [prior.intercept_sd .* ones(1, 4); repmat(prior.slope_sd, size(layout.B, 1) - 1, 1)];
C(sub2ind(size(C), layout.B(:), layout.B(:))) = sd(:).^2;
blocks = {'r', 'O', 'T', 'PT', 'PO', 'OT'}; S = {h.S.id, h.S.occ, h.S.trl, h.S.tid, h.S.oid, h.S.to};
for b = 1:numel(blocks)
    ix = layout.(blocks{b});
    for level = 1:size(ix, 1)
        C(ix(level, :), ix(level, :)) = S{b};
    end
end
end

function K = localKeptFromPlain(d, eff)
% The program's saved linear functionals as functions of plain effects.
total = d.xp * eff.B + eff.r;
total(:, 1:2) = total(:, 1:2) + mean(eff.T, 1) + mean(eff.O, 1) + mean(eff.PT, 1) + mean(eff.PO, 1) + mean(eff.OT, 1);
K.total_person = total;
K.H_trl = localIsometry(d.ntrl)' * eff.T;
K.H_occ = localIsometry(d.nocc)' * eff.O;
K.H_tid = localIsometry(d.ntid)' * eff.PT;
K.H_po = localIsometry(d.noid)' * eff.PO;
K.H_ot = localIsometry(d.nto)' * eff.OT;
end

function v = localPack(K)
v = [reshape(K.total_person', [], 1); reshape(K.H_trl', [], 1); reshape(K.H_occ', [], 1); ...
    reshape(K.H_tid', [], 1); reshape(K.H_po', [], 1); reshape(K.H_ot', [], 1)];
end

function L = localLinearMap(d, layout)
% Dense matrix with K = L*theta, assembled column by column from unit vectors.
L = [];
for j = 1:layout.size
    theta = zeros(layout.size, 1); theta(j) = 1;
    col = localPack(localKeptFromPlain(d, localUnpack(layout, theta)));
    if isempty(L), L = zeros(numel(col), layout.size); end
    L(:, j) = col;
end
end

function eff = localUnpack(layout, theta)
for f = {'B', 'r', 'O', 'T', 'PT', 'PO', 'OT'}
    eff.(f{1}) = theta(layout.(f{1}));
end
end

function info = localInformation(d, constant)
% Brute-force constant * diag(V' * diag(counts) * V) for every sampled coordinate.
facets = {'H_trl', d.t, d.ntrl; 'H_occ', d.o, d.nocc; 'H_tid', d.tid, d.ntid; 'H_po', d.oid, d.noid; 'H_ot', d.to, d.nto};
for b = 1:size(facets, 1)
    V = localIsometry(facets{b, 3}); out = zeros(facets{b, 3} - 1, 2);
    for e = 1:2
        counts = accumarray(facets{b, 2}(d.e == e), 1, [facets{b, 3} 1]);
        out(:, e) = constant * (V.^2)' * counts;
    end
    info.(facets{b, 1}) = out;
end
end

function [h, lp] = localHyper(get, blocks, dims, prior)
% Covariance matrices and the hyperprior kernel from one draw's SDs and Cholesky factors.
lp = 0;
for b = 1:numel(blocks)
    name = blocks{b}; k = dims(b);
    sd = arrayfun(@(i) get(sprintf('sd_%s.%d', name, i)), 1:k);
    Lc = zeros(k);
    for i = 1:k
        for j = 1:k
            Lc(i, j) = get(sprintf('L_%s.%d.%d', name, i, j));
        end
    end
    h.sd.(name) = sd; h.S.(name) = diag(sd) * (Lc * Lc') * diag(sd);
    h.factor.(name) = sd(:).*Lc;
    spec = prior.sd.(name);
    switch spec.family
        case 'halft3',     lp = lp + sum(-2 * log1p((sd ./ spec.scale).^2 / 3));
        case 'halfnormal', lp = lp + sum(-sd.^2 ./ (2 * spec.scale.^2));
        otherwise, error('densityReference:prior', 'Unknown SD prior family %s.', spec.family);
    end
    lp = lp - sum((sd / prior.tail).^4);
    for i = 2:k
        lp = lp + (k - i + 2 * prior.lkj - 2) * log(Lc(i, i));   % LKJ(shape) on the Cholesky factor
    end
end
end

function K = localKeptFromDraw(d, get)
% K rebuilt from the program's saved transformed parameters for one draw.
grab = @(name, n, k) cell2mat(arrayfun(@(i) arrayfun(@(j) get(sprintf('%s.%d.%d', name, i, j)), 1:k), (1:n)', 'UniformOutput', false));
K.total_person = grab('total_person', d.nsub, 4);
K.H_trl = localIsometry(d.ntrl)' * grab('d_trl', d.ntrl, 2);
K.H_occ = localIsometry(d.nocc)' * grab('d_occ', d.nocc, 2);
K.H_tid = localIsometry(d.ntid)' * grab('d_tid', d.ntid, 2);
K.H_po = localIsometry(d.noid)' * grab('d_oid', d.noid, 2);
K.H_ot = localIsometry(d.nto)' * grab('d_to', d.nto, 2);
end

function err = localRecoveryError(d, get, K)
% Largest absolute error with which the regenerated plain effects of one draw
% reproduce the sampled coordinates: person totals equal the coefficient part
% plus the person effect plus, for the two mean columns, the level means of the
% five other blocks; each other block equals its zero-sum part plus its level mean.
grab = @(name, n, k) cell2mat(arrayfun(@(i) arrayfun(@(j) get(sprintf('%s.%d.%d', name, i, j)), 1:k), (1:n)', 'UniformOutput', false));
B = grab('B', d.ncoef, 4); r = grab('r_id', d.nsub, 4);
blocks = {'trl', d.ntrl; 'occ', d.nocc; 'tid', d.ntid; 'oid', d.noid; 'to', d.nto};
grand = zeros(1, 2); err = 0;
for b = 1:size(blocks, 1)
    plain = grab(['r_' blocks{b, 1}], blocks{b, 2}, 2);
    zero_sum = grab(['d_' blocks{b, 1}], blocks{b, 2}, 2);
    grand = grand + mean(plain, 1);
    err = max(err, localLargest(abs(plain - mean(plain, 1) - zero_sum)));
end
rebuilt = d.xp * B + r;
rebuilt(:, 1:2) = rebuilt(:, 1:2) + grand;
err = max(err, localLargest(abs(rebuilt - K.total_person)));
end

function [eta, logsig] = localPredictor(d, K)
% Linear predictor (log mean) and log residual SD as the program computes them from K.
at = @(M, row) M(sub2ind(size(M), row, d.e));
dtrl = localIsometry(d.ntrl) * K.H_trl; docc = localIsometry(d.nocc) * K.H_occ;
dtid = localIsometry(d.ntid) * K.H_tid; doid = localIsometry(d.noid) * K.H_po; dto = localIsometry(d.nto) * K.H_ot;
eta = at(K.total_person, d.p) + at(dtrl, d.t) + at(docc, d.o) + at(dtid, d.tid) + at(doid, d.oid) + at(dto, d.to);
logsig = K.total_person(sub2ind(size(K.total_person), d.p, d.e + 2));
end

function ll = localGammaLogLik(y, eta, logsig)
% Gamma log likelihood of all scores: the sum of the row terms. The value is the
% one this function returned before the row terms were exposed (same
% expression, same summation).
ll = sum(localGammaLogTerms(y, eta, logsig));
end

function terms = localGammaLogTerms(y, eta, logsig)
% Gamma log density of each score, with mean exp(eta) and SD exp(logsig):
% shape (mu/sigma)^2 and rate mu/sigma^2, all constants included. One term per
% row, in the row order of the data.
mu = exp(eta); sg = exp(logsig);
shape = (mu ./ sg).^2; rate = mu ./ sg.^2;
terms = shape .* log(rate) - gammaln(shape) + (shape - 1) .* log(y) - rate .* y;
end

%======================================================================================
% cell-coordinate mode
%======================================================================================
function report = localCompareCell(d, names, x, lp, prior, pieces, rowIds)
% The comparison for a program that samples cell coordinates. Same reference
% density as the first mode (dense Gaussian prior of the kept coordinates,
% likelihood, hyperprior), on the full-grid layout, with the kept coordinates
% rebuilt from the sampled ones and the log Jacobians of those maps.
%
% THREE-PIECE MODE (PIECES not empty; see compare). Nothing of the report
% changes; the field report.pieces is added, with one row per compared draw:
%   full                   CmdStan's log density of the whole program (LP)
%   without_likelihood     CmdStan's log density of the program without its
%                          likelihood statement
%   rest_reference         the reference without its likelihood:
%                          lpGauss + lpJac + lpHyper
%   likelihood_reference   the reference's likelihood (the sum of its row terms)
%   joint                  the program's own row-by-row sum, joint_log_lik, as
%                          the run saved it (NaN when the program saves none)
%   totals                 the four sums that a vectorized gamma_lpdf forms,
%                          [sum lgamma(shape), sum shape*log(rate),
%                           sum (shape-1)*log(y), sum rate*y]
%   absolute_totals        the same four sums over the absolute values of
%                          their terms (what bounds the partial sums)
%   state_sensitivity      sum over the scores of
%                          |dl/d eta| max(1, |eta|) + |dl/d logsig| max(1, |logsig|),
%                          l the log density of one score
%   accumulated            |lpGauss| + |lpJac| + |lpHyper| + |likelihood|
% and pieces.n_scores, pieces.log_shift. The last four per-draw entries are
% SIZES, from which the caller derives how far a vectorized likelihood
% statement may differ from the row-by-row sum by rounding alone.
withPieces = ~isempty(pieces);
explicit = ~isempty(rowIds);
col = containers.Map(names, 1:numel(names));
if isempty(prior.center)
    assert(~isempty(d.center), 'densityReference:center', 'The data file carries no intercept prior centers.');
    prior.center = d.center;
end
c = localCellConstants(d, prior);
layout = localLayoutGrid(d);
L = localLinearMapGrid(d, layout);
priorMean = localPriorMean(layout, prior);
meanK = L * priorMean;
ixB = layout.B(:);
if explicit
    assert(iscellstr(rowIds) && numel(rowIds) == size(x,1) && numel(unique(rowIds)) == size(x,1) && ...
        numel(lp) == size(x,1), 'densityReference:rows', 'Each replay state requires one unique ID and one log density.');
    pick = 1:size(x,1);
else
    pick = PsyRATGammaDifftrtDensityReference.trajectoryRows(size(x, 1));
end
diffs = nan(numel(pick), 1); sdlo = inf(1, 6); sdhi = -inf(1, 6);
evaluationErrors = repmat({''}, 1, numel(pick));
condition = zeros(numel(pick), 1); conditionalError = nan(numel(pick), 1); recovery = NaN;
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
hasConditional = isKey(col, 'coefficient_conditional_mean.1');
% Regenerated person log residual-SD effects: columns 3 and 4 of r_id in the
% program of the recorded fits, r_id_scale in the prototype fixture.
effects = '';
if isKey(col, 'B.1.1') && isKey(col, 'r_id.1.3'), effects = 'r_id'; end
if isKey(col, 'B.1.1') && isKey(col, 'r_id_scale.1.1'), effects = 'r_id_scale'; end
hasSaved = isKey(col, 'cell_total1.1.1') && isKey(col, 'total_person.1.1');
saved = NaN;
% The coefficient outputs that consumers read: copies of entries of B and of
% its reported conditional moments.
hasCopies = isKey(col, 'B.1.1') && isKey(col, 'b.1') && isKey(col, 'b_conditional_mean.1') && hasConditional;
copies = NaN;
% The joint log likelihood of the scores, in total and per event, when the
% program saves it (that of the recorded fits does; the older ones do not). The
% reference values come from the reference's own predictor (rebuilt from the
% sampled coordinates, not read from the program) and its own event membership
% (d.e, from meas2), so no part of the comparison reuses the program's text.
hasJoint = isKey(col, 'joint_log_lik') && isKey(col, 'joint_log_lik_event.1') && isKey(col, 'joint_log_lik_event.2');
jointReference = zeros(numel(pick), 3);          % [total, event 1, event 2] per compared draw
jointErrors = nan(numel(pick), 3);               % |saved - reference|, NaN when not saved
jointExacts = nan(numel(pick), 1);               % |joint_log_lik - (event 1 + event 2)| per compared draw
jointFinite = true(numel(pick), 1);              % saved and reference values all finite at the draw
if withPieces
    assert(numel(pieces.lp_without_likelihood) == size(x, 1), 'densityReference:pieces', ...
        'lp_without_likelihood holds %d values for %d draws.', numel(pieces.lp_without_likelihood), size(x, 1));
    np = numel(pick);
    P = struct('full', reshape(lp(pick), np, 1), 'without_likelihood', reshape(pieces.lp_without_likelihood(pick), np, 1), ...
        'rest_reference', nan(np, 1), 'likelihood_reference', nan(np, 1), 'joint', nan(np, 1), ...
        'totals', nan(np, 4), 'absolute_totals', nan(np, 4), 'state_sensitivity', nan(np, 1), ...
        'accumulated', nan(np, 1), 'n_scores', numel(d.meas), 'log_shift', pieces.log_shift);
end
for a = 1:numel(pick)
    row = x(pick(a), :);
    get = @(name) row(col(name));
    grab = @(name, n, k) cell2mat(arrayfun(@(i) arrayfun(@(j) get(sprintf('%s.%d.%d', name, i, j)), 1:k), (1:n)', 'UniformOutput', false));
    [h, lpHyper] = localHyper(get, blocks, dims, prior);
    for b = 1:6
        sdlo(b) = min(sdlo(b), min(h.sd.(blocks{b}))); sdhi(b) = max(sdhi(b), max(h.sd.(blocks{b})));
    end
    s = struct('u', cat(3, grab('u_po1', d.nsub, d.nocc), grab('u_po2', d.nsub, d.nocc)), ...
        'S_dev', grab('S_dev', d.nsub, 2), 'w_trl', grab('w_trl', d.ntrl - 1, 2), ...
        'w_tid', grab('w_tid', d.ntid - 1, 2), 'w_to', grab('w_to', (d.ntrl - 1) * (d.nocc - 1), 2));
    % Compute the condition independently of any predictor or native
    % output. A numerical issue at one explicit row leaves others visible.
    try
        [C, Sigma] = localCellCovariance(layout, L, h, prior);
        condition(a) = cond(C);
        [K, lpJac, Y] = localKeptFromSampled(d, c, s, h);
        if explicit
            % A6 retains the independently computed dense condition. In the
            % prior, centered facet contrasts are independent of the person
            % totals. Propagate the person root without forming its Gram
            % matrix, which loses precision in low-SD person directions.
            nPerson = 4*d.nsub;
            U = localA6PersonUpper(d, h.factor, prior);
            Rother = chol(C(nPerson+1:end,nPerson+1:end), 'lower');
        end
        if ~explicit || hasConditional
            R = chol(C, 'lower');
        end
    catch err
        if ~explicit, rethrow(err); end
        if condition(a) == 0, condition(a) = NaN; end
        evaluationErrors{a} = sprintf('%s: %s', err.identifier, err.message);
        continue
    end
    if ~isempty(effects)
        % The person log residual-SD totals are the coefficient part plus the
        % regenerated person effects (exact algebra in generated quantities).
        B = grab('B', d.ncoef, 4);
        if strcmp(effects, 'r_id')
            regenerated = grab('r_id', d.nsub, 4); regenerated = regenerated(:, 3:4);
        else
            regenerated = grab('r_id_scale', d.nsub, 2);
        end
        thisError = localLargest(abs(K.total_person(:, 3:4) - (d.xp * B(:, 3:4) + regenerated)));
        recovery = max([recovery thisError]);          % max ignores the initial NaN
    end
    if hasSaved
        % What the program saves for its consumers must be what the reference
        % rebuilds from the sampled coordinates.
        thisError = max([localLargest(abs(grab('cell_total1', d.nsub, d.nocc) - Y(:, :, 1))), ...
            localLargest(abs(grab('cell_total2', d.nsub, d.nocc) - Y(:, :, 2))), ...
            localLargest(abs(grab('total_person', d.nsub, 4) - K.total_person))]);
        saved = max([saved thisError]);
    end
    if hasCopies
        copies = max([copies localCopyError(d, get, grab)]);
    end
    centered = localPackGrid(K) - meanK;
    if explicit
        z = [U' \ centered(1:nPerson); Rother \ centered(nPerson+1:end)];
        logRootDet = sum(log(abs(diag(U)))) + sum(log(diag(Rother)));
    else
        z = R \ centered;
        logRootDet = sum(log(diag(R)));
    end
    if hasConditional
        W = R \ (L * Sigma(:, ixB));
        refMean = priorMean(ixB) + W' * (R \ centered);
        refCov = Sigma(ixB, ixB) - W' * W;
        nb = numel(ixB);
        progMean = arrayfun(@(k) get(sprintf('coefficient_conditional_mean.%d', k)), (1:nb)');
        progCov = zeros(nb);
        for i = 1:nb
            for j = 1:nb
                progCov(i, j) = get(sprintf('coefficient_conditional_covariance.%d.%d', i, j));
            end
        end
        conditionalError(a) = localLargest([abs(progMean - refMean); abs(progCov(:) - refCov(:))]);
    end
    lpGauss = -0.5 * (z' * z) - logRootDet - 0.5 * numel(z) * log(2 * pi);
    [eta, logsig] = localPredictorGrid(d, c, K);
    diffs(a) = lp(pick(a)) - (lpGauss + lpJac + localGammaLogLik(d.meas, eta, logsig) + lpHyper);
    % The same row terms, kept per row so that they can be summed by event.
    % (The line above is left as it was; summing the terms gives the same value.)
    terms = localGammaLogTerms(d.meas, eta, logsig);
    jointReference(a, :) = [sum(terms), sum(terms(d.e == 1)), sum(terms(d.e == 2))];
    if hasJoint
        savedJoint = [get('joint_log_lik'), get('joint_log_lik_event.1'), get('joint_log_lik_event.2')];
        jointErrors(a, :) = abs(savedJoint - jointReference(a, :));
        jointExacts(a) = abs(savedJoint(1) - (savedJoint(2) + savedJoint(3)));
        jointFinite(a) = all(isfinite([savedJoint, jointReference(a, :)]));
    end
    if withPieces
        % The parts of the reference at this draw, kept apart (the statement
        % that forms diffs above is unchanged and uses the same values).
        P.rest_reference(a) = lpGauss + lpJac + lpHyper;
        P.likelihood_reference(a) = jointReference(a, 1);
        if hasJoint, P.joint(a) = savedJoint(1); end
        [P.totals(a, :), P.absolute_totals(a, :), P.state_sensitivity(a)] = ...
            localGammaSizes(d.meas, eta, logsig, pieces.log_shift);
        % (under a shift the likelihood of the shifted scores is the
        % likelihood here minus the shift once per score)
        P.accumulated(a) = abs(lpGauss) + abs(lpJac) + abs(lpHyper) + ...
            abs(jointReference(a, 1) - numel(d.meas) * pieces.log_shift);
    end
end
allowance = 1e-9 + 1e-14 * condition;
% Largest errors of the saved joint log likelihood; NaN when it is not saved.
% A non-finite saved or reference value must fail, not drop out of the maximum
% (MATLAB's max ignores NaN by default): the maxima include NaN, and the rows of
% draws.csv at which a value is not finite are reported for the caller to fail on.
joint = NaN; jointTotal = NaN; jointEvent = NaN; jointExact = NaN; jointNonfinite = zeros(0, 1);
if hasJoint
    joint = max(jointErrors, [], 'all', 'includenan');
    jointTotal = max(jointErrors(:, 1), [], 'includenan');
    jointEvent = max(jointErrors(:, 2:3), [], 'all', 'includenan');
    jointExact = max(jointExacts, [], 'includenan');
    jointNonfinite = pick(~jointFinite);
    jointNonfinite = jointNonfinite(:);
end
report = struct('deviation', max(abs(diffs - mean(diffs))), 'constant', mean(diffs), ...
    'excess', max(abs(diffs - median(diffs)) ./ allowance), ...
    'conditional', max(conditionalError ./ allowance), 'conditional_error', max(conditionalError), ...
    'lp_range', max(lp(pick)) - min(lp(pick)), 'ndraws', numel(pick), 'ncoordinates', size(L, 1), ...
    'sd_range', [sdlo; sdhi], 'differences', diffs, 'recovery', recovery, 'center', prior.center, ...
    'condition', condition, 'rows', pick(:), 'origin', c.origin, 'saved', saved, 'copies', copies, ...
    'allowance', allowance, 'joint', joint, 'joint_total', jointTotal, 'joint_event', jointEvent, ...
    'joint_exact', jointExact, 'joint_errors', jointErrors, 'joint_reference', jointReference, ...
    'has_joint', hasJoint, 'joint_nonfinite', jointNonfinite, 'joint_nfinite', nnz(jointFinite & hasJoint));
if withPieces
    report.pieces = P;
end
if explicit
    report.row_ids = reshape(rowIds, 1, []);
    report.evaluation_errors = evaluationErrors;
end
end

function U = localA6PersonUpper(d, factor, prior)
% Square root of the person-total marginal under the independent plain
% effects. The columns carry coefficient, person, PO-mean and shared level
% mean contributions separately, in the person-major order of localPackGrid.
n = d.nsub; no = d.nocc; nt = d.ntrl;
coefficientSD = [prior.intercept_sd.*ones(1,4); repmat(prior.slope_sd,size(d.xp,2)-1,1)];
coefficient = kron(d.xp,eye(4)).*reshape(coefficientSD',1,[]);
person = kron(eye(n),factor.id);
personOccasion = kron(eye(n),[factor.oid/sqrt(no); zeros(2,2)]);
means = [factor.occ/sqrt(no), factor.trl/sqrt(nt), ...
    factor.tid/sqrt(d.ntid), factor.to/sqrt(nt*no)];
shared = repmat([means; zeros(2,size(means,2))],n,1);
F = [coefficient,person,personOccasion,shared];
[~,U] = qr(F',0);
pivots = abs(diag(U));
assert(all(isfinite(pivots) & pivots > 0), 'densityReference:personRoot', ...
    'The person covariance factor is rank deficient at working precision.');
end

function [C, Sigma] = localCellCovariance(layout, L, h, prior)
Sigma = localCovariance(layout, h, prior);
C = L * Sigma * L';
C = (C + C') / 2;
end

function [totals, absoluteTotals, sensitivity] = localGammaSizes(y, eta, logsig, shift)
% SIZES of what a vectorized Gamma log density of all scores adds up (three-
% piece mode of localCompareCell). Stan Math's gamma_lpdf with vector
% arguments forms four sums over the scores and combines them at the end,
%   -sum(lgamma(shape)) + sum(shape .* log(rate)) + sum((shape - 1) .* log(y)) - sum(rate .* y),
% so its rounding error grows with the sizes of those four sums, which can
% be far larger than the log likelihood they cancel to.
%   y, eta, logsig   the scores, log means, and log SDs of the reference
%   shift            0, or k ln 10: the sizes are then those for the scores
%                    y * 10^k with log mean eta + shift and log SD
%                    logsig + shift (shape unchanged, log rate smaller by the
%                    shift, log score larger by it, rate times score unchanged)
%   totals           the four sums, in the order above (signed)
%   absoluteTotals   the four sums over the absolute values of the terms
%   sensitivity      sum over the scores of |dl/d eta| max(1, |eta + shift|)
%                    + |dl/d logsig| max(1, |logsig + shift|), where l is the
%                    log density of one score: how much the row-by-row sum
%                    moves when the log mean and the log SD of every score
%                    move by one unit roundoff, relative to their size
% These are sizes for a bound, not values of an identity: no difference is
% taken of them, and an error of a few units roundoff in them is immaterial.
y = y(:); eta = eta(:); logsig = logsig(:);
shape = exp(2 * (eta - logsig));                 % (mu / sigma)^2
logRate = eta - 2 * logsig - shift;              % log(mu / sigma^2), for the shifted scores
logY = log(y) + shift;
rateY = exp(eta - 2 * logsig) .* y;              % rate times score: the same with and without the shift
terms = [gammaln(shape), shape .* logRate, (shape - 1) .* logY, rateY];
totals = sum(terms, 1);
absoluteTotals = sum(abs(terms), 1);
% l = shape log(rate) - lgamma(shape) + (shape - 1) log(y) - rate y, with
% shape = exp(2 (eta - logsig)) and rate = exp(eta - 2 logsig):
%   dl/d shape = log(rate) - psi(shape) + log(y),   dl/d rate = shape / rate - y
%   d shape/d eta = 2 shape, d shape/d logsig = -2 shape, d rate/d eta = rate, d rate/d logsig = -2 rate
% (log(rate) + log(y) does not depend on the shift.)
core = shape .* (logRate + logY - psi(shape));
dEta = 2 * core + (shape - rateY);
dLogsig = -2 * core - 2 * (shape - rateY);
sensitivity = sum(abs(dEta) .* max(1, abs(eta + shift)) + abs(dLogsig) .* max(1, abs(logsig + shift)));
end

function err = localCopyError(d, get, grab)
% Largest difference between the coefficient outputs and the entries of B (and
% of its reported conditional moments) that they are stated to be, for one draw:
%   b(e)     = intercept of the log mean of event e           B(1, e)
%   b_sigma(e) = intercept of the log residual SD of event e  B(1, e + 2)
%   b_dim(2j - 2 + e), b_sigma_dim(2j - 2 + e) = coefficient of moderator
%            column j of event e                               B(j + 1, e), B(j + 1, e + 2)
%   b_conditional_mean and b_conditional_covariance = the four intercept
%            entries of the conditional moments, whose vector stacks the
%            columns of B (entry (e - 1) * ncoef + 1 is the intercept of column e).
q = d.ncoef;
B = grab('B', q, 4);
err = 0;
for e = 1:2
    err = max([err, localLargest([abs(get(sprintf('b.%d', e)) - B(1, e)), abs(get(sprintf('b_sigma.%d', e)) - B(1, e + 2))])]);
    for j = 1:(q - 1)
        err = max([err, localLargest([abs(get(sprintf('b_dim.%d', 2 * j - 2 + e)) - B(j + 1, e)), ...
            abs(get(sprintf('b_sigma_dim.%d', 2 * j - 2 + e)) - B(j + 1, e + 2))])]);
    end
end
at = (0:3) * q + 1;
for e = 1:4
    err = max(err, localLargest(abs(get(sprintf('b_conditional_mean.%d', e)) - get(sprintf('coefficient_conditional_mean.%d', at(e))))));
    for f = 1:4
        err = max(err, localLargest(abs(get(sprintf('b_conditional_covariance.%d.%d', e, f)) ...
            - get(sprintf('coefficient_conditional_covariance.%d.%d', at(e), at(f))))));
    end
end
end

function e = localLargest(v)
% The largest of the absolute errors V of one criterion at one draw, with
% Inf when a value is not a finite number.
%
% WHY (second reviewer of the Stage A runner, finding 14). MATLAB's max
% leaves NaN out. An output of the program that is NaN at a draw (a generated
% copy of a coefficient, a regenerated effect, a saved total, a conditional
% moment) gave a NaN error, which the maxima of this file dropped: the
% criterion then reported the largest error of the OTHER entries, which can
% be zero, and a check that reads "copies == 0" or "recovery < tolerance"
% passed. A value that is not finite is not an agreement. Inf is returned
% (and not NaN) because the maxima over the draws start at NaN where a
% criterion does not apply to a program, and max([NaN Inf]) is Inf while a
% NaN would be dropped again; Inf fails every rule of the forms "below a
% tolerance" and "equal to zero", for every caller of this class.
v = v(:);
if any(~isfinite(v))
    e = Inf;
else
    e = max(v);
end
end

function c = localCellConstants(d, prior)
% Fixed quantities of the cell-coordinate maps for design D: the zero-sum
% isometries, the information constants (the per-observation constant times
% counts, pushed through the squared isometries where a block is sampled in
% isometric coordinates), and the origins of the sampled coordinates.
c.Vp = localIsometry(d.nsub); c.Vo = localIsometry(d.nocc);
c.Vt = localIsometry(d.ntrl); c.Vpt = localIsometry(d.ntid);
k = prior.information;
cellsPO = accumarray([d.p d.o d.e], 1, [d.nsub d.nocc 2]);     % observations per participant, occasion, event
cellsOT = accumarray([d.t d.o d.e], 1, [d.ntrl d.nocc 2]);     % per trial level, occasion, event
c.info.po = k * cellsPO;
c.info.trl = zeros(d.ntrl - 1, 2); c.info.tid = zeros(d.ntid - 1, 2);
c.info.to = zeros((d.ntrl - 1) * (d.nocc - 1), 2);
for e = 1:2
    c.info.trl(:, e) = k * (c.Vt.^2)' * accumarray(d.t(d.e == e), 1, [d.ntrl 1]);
    c.info.tid(:, e) = k * (c.Vpt.^2)' * accumarray(d.tid(d.e == e), 1, [d.ntid 1]);
    c.info.to(:, e) = reshape(k * (c.Vt.^2)' * cellsOT(:, :, e) * (c.Vo.^2), [], 1);   % column-major, as the program stacks the grid
end
origin = 'centers';
if isfield(prior, 'cell_origin'), origin = prior.cell_origin; end
switch origin
    case 'centers'
        c.origin = prior.center(:)';
    case 'sample'
        y1 = d.meas(d.e == 1); y2 = d.meas(d.e == 2);
        c.origin = [log(mean(y1)), log(mean(y2)), ...
            0.5 * log(mean((y1 - mean(y1)).^2)), 0.5 * log(mean((y2 - mean(y2)).^2))];
    otherwise
        error('densityReference:origin', 'Unknown origin of the cell coordinates: %s.', origin);
end
assert(numel(c.origin) == 4, 'densityReference:origin', 'Four origins are needed (two log means, two log SDs).');
end

function layout = localLayoutGrid(d)
% As localLayout, with the two occasion interactions on their full grids. The
% level of a grid cell is (occasion - 1) * rows + row, column-major.
names = {'B', 'r', 'O', 'T', 'PT', 'PO', 'OT'};
levels = [d.ncoef, d.nsub, d.nocc, d.ntrl, d.ntid, d.nsub * d.nocc, d.ntrl * d.nocc];
width = [4 4 2 2 2 2 2];
layout = struct('size', 0); k = 0;
for b = 1:numel(names)
    layout.(names{b}) = reshape(k + (1:levels(b) * width(b)), width(b), levels(b))';   % level x column
    k = k + levels(b) * width(b);
end
layout.size = k;
end

function K = localKeptFromPlainGrid(d, eff)
% The kept coordinates of the cell-coordinate program as functions of plain
% effects. Person totals carry the row means of the person-by-occasion grid
% and the level means of the trial totals, the occasion effects, and the
% person-by-trial effects. Trial totals carry the row means of the
% trial-by-occasion grid; occasion totals carry the column means of both
% grids. What remains of each grid is doubly centered.
n = d.nsub; no = d.nocc; nt = d.ntrl;
Vp = localIsometry(n); Vo = localIsometry(no); Vt = localIsometry(nt);
total = d.xp * eff.B + eff.r;
trialTotal = zeros(nt, 2); occasionTotal = zeros(no, 2);
K.H_po = zeros(n - 1, no - 1, 2); K.H_ot = zeros(nt - 1, no - 1, 2);
for e = 1:2
    po = reshape(eff.PO(:, e), n, no); ot = reshape(eff.OT(:, e), nt, no);
    trialTotal(:, e) = eff.T(:, e) + mean(ot, 2);
    occasionTotal(:, e) = eff.O(:, e) + mean(po, 1)' + mean(ot, 1)';
    total(:, e) = total(:, e) + mean(po, 2) + mean(trialTotal(:, e)) + mean(eff.O(:, e)) + mean(eff.PT(:, e));
    K.H_po(:, :, e) = Vp' * po * Vo;
    K.H_ot(:, :, e) = Vt' * ot * Vo;
end
K.total_person = total;
K.H_trl = Vt' * trialTotal;
K.H_occ = Vo' * occasionTotal;
K.H_tid = localIsometry(d.ntid)' * eff.PT;
end

function v = localPackGrid(K)
v = [reshape(K.total_person', [], 1); reshape(K.H_trl', [], 1); reshape(K.H_occ', [], 1); ...
    reshape(K.H_tid', [], 1); K.H_po(:); K.H_ot(:)];
end

function L = localLinearMapGrid(d, layout)
% Dense matrix with K = L*theta on the full-grid layout, from unit vectors.
L = [];
for j = 1:layout.size
    theta = zeros(layout.size, 1); theta(j) = 1;
    col = localPackGrid(localKeptFromPlainGrid(d, localUnpack(layout, theta)));
    if isempty(L), L = zeros(numel(col), layout.size); end
    L(:, j) = col;
end
end

function V = localPersonCovariance(d, h)
% Nominal prior covariance of one participant's 2*NOCC cell totals, the two
% events in blocks: the person effect is common to that participant's
% occasions, the person-by-occasion effect is specific to each.
V = kron(h.S.id(1:2, 1:2), ones(d.nocc)) + kron(h.S.oid, eye(d.nocc));
end

function Lp = localPersonFactor(Vinv, info)
% Lower Cholesky factor of the per-person precision V^-1 + D_p.
A = Vinv + diag(info);
Lp = chol((A + A') / 2, 'lower');
end

function [H, logJac, S] = localPartial(w, Sigma, info)
% Symmetric partial noncentering, row by row: H(i,:) = w(i,:) * S_i with
% S_i = (inv(Sigma) + diag(info(i,:)))^(-1/2), and the sum of log det S_i.
% S is the root of the last row (returned for the self-checks).
H = zeros(size(w)); logJac = 0; S = [];
P = inv(Sigma); P = (P + P') / 2;
for i = 1:size(w, 1)
    [Q, D] = eig(P + diag(info(i, :)));
    lambda = diag(D);
    S = Q * diag(1 ./ sqrt(lambda)) * Q';
    H(i, :) = w(i, :) * S;
    logJac = logJac - 0.5 * sum(log(lambda));
end
end

function [K, logJac, Y] = localKeptFromSampled(d, c, s, h)
% Kept coordinates from the sampled ones, the log Jacobian of the maps, and the
% cell totals Y (NSUB x NOCC x 2) from which the person side of K is formed.
%   s.u      NSUB x NOCC x 2   whitened cell coordinates of the two events
%   s.S_dev  NSUB x 2          person log residual-SD totals, from their origin
%   s.w_trl, s.w_tid, s.w_to   partially noncentered trial-side coordinates
n = d.nsub; no = d.nocc;
Vinv = inv(localPersonCovariance(d, h)); Vinv = (Vinv + Vinv') / 2;
Y = zeros(n, no, 2); logJac = 0;
for p = 1:n
    Lp = localPersonFactor(Vinv, [c.info.po(p, :, 1), c.info.po(p, :, 2)]);
    y = Lp' \ [s.u(p, :, 1), s.u(p, :, 2)]';
    Y(p, :, 1) = c.origin(1) + y(1:no)';
    Y(p, :, 2) = c.origin(2) + y(no + 1:end)';
    logJac = logJac - sum(log(diag(Lp)));
end
K.total_person = [mean(Y(:, :, 1), 2), mean(Y(:, :, 2), 2), s.S_dev + c.origin(3:4)];
K.H_occ = zeros(no - 1, 2); K.H_po = zeros(n - 1, no - 1, 2);
for e = 1:2
    contrasts = Y(:, :, e) * c.Vo;                 % each participant's occasion contrasts
    K.H_occ(:, e) = mean(contrasts, 1)';           % their mean over participants: the occasion totals
    K.H_po(:, :, e) = c.Vp' * contrasts;           % what differs between participants
end
[K.H_trl, j1] = localPartial(s.w_trl, h.S.trl + h.S.to / no, c.info.trl);
[K.H_tid, j2] = localPartial(s.w_tid, h.S.tid, c.info.tid);
[grid, j3] = localPartial(s.w_to, h.S.to, c.info.to);
K.H_ot = cat(3, reshape(grid(:, 1), d.ntrl - 1, no - 1), reshape(grid(:, 2), d.ntrl - 1, no - 1));
logJac = logJac + j1 + j2 + j3;
end

function s = localSampledFromKept(d, c, K, h)
% Inverse of localKeptFromSampled (used by the self-checks only).
n = d.nsub; no = d.nocc;
Vinv = inv(localPersonCovariance(d, h)); Vinv = (Vinv + Vinv') / 2;
s.u = zeros(n, no, 2);
Y = zeros(n, no, 2);
for e = 1:2
    Y(:, :, e) = K.total_person(:, e) + (c.Vo * K.H_occ(:, e))' + c.Vp * K.H_po(:, :, e) * c.Vo';
end
for p = 1:n
    Lp = localPersonFactor(Vinv, [c.info.po(p, :, 1), c.info.po(p, :, 2)]);
    u = Lp' * [Y(p, :, 1) - c.origin(1), Y(p, :, 2) - c.origin(2)]';
    s.u(p, :, 1) = u(1:no)'; s.u(p, :, 2) = u(no + 1:end)';
end
s.S_dev = K.total_person(:, 3:4) - c.origin(3:4);
s.w_trl = localUnpartial(K.H_trl, h.S.trl + h.S.to / no, c.info.trl);
s.w_tid = localUnpartial(K.H_tid, h.S.tid, c.info.tid);
s.w_to = localUnpartial([reshape(K.H_ot(:, :, 1), [], 1), reshape(K.H_ot(:, :, 2), [], 1)], h.S.to, c.info.to);
end

function w = localUnpartial(H, Sigma, info)
% Inverse of localPartial: w(i,:) = H(i,:) * (inv(Sigma) + diag(info(i,:)))^(1/2).
w = zeros(size(H));
P = inv(Sigma); P = (P + P') / 2;
for i = 1:size(H, 1)
    [Q, D] = eig(P + diag(info(i, :)));
    w(i, :) = H(i, :) * (Q * diag(sqrt(diag(D))) * Q');
end
end

function [eta, logsig] = localPredictorGrid(d, c, K)
% Linear predictor and log residual SD from the kept coordinates of the
% cell-coordinate program.
at = @(M, row) M(sub2ind(size(M), row, d.e));
dtrl = c.Vt * K.H_trl; docc = c.Vo * K.H_occ; dtid = c.Vpt * K.H_tid;
eta = at(K.total_person, d.p) + at(dtrl, d.t) + at(docc, d.o) + at(dtid, d.tid);
for e = 1:2
    gpo = c.Vp * K.H_po(:, :, e) * c.Vo';           % doubly centered person-by-occasion grid
    got = c.Vt * K.H_ot(:, :, e) * c.Vo';           % doubly centered trial-by-occasion grid
    rows = d.e == e;
    eta(rows) = eta(rows) + gpo(sub2ind(size(gpo), d.p(rows), d.o(rows))) ...
        + got(sub2ind(size(got), d.t(rows), d.o(rows)));
end
logsig = K.total_person(sub2ind(size(K.total_person), d.p, d.e + 2));
end

function [eta, logsig] = localPredictorPlainGrid(d, eff)
% The plain model's predictor on the full-grid layout.
base = d.xp * eff.B + eff.r;
at = @(M, row) M(sub2ind(size(M), row, d.e));
eta = at(base, d.p) + at(eff.O, d.o) + at(eff.T, d.t) + at(eff.PT, d.tid) ...
    + at(eff.PO, (d.o - 1) * d.nsub + d.p) + at(eff.OT, (d.o - 1) * d.ntrl + d.t);
logsig = base(sub2ind(size(base), d.p, d.e + 2));
end

function h = localRandomHyper(stream)
% Random covariance matrices of the six blocks (for the self-checks).
names = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
for b = 1:numel(names)
    k = dims(b);
    sd = 0.3 * exp(0.5 * randn(stream, 1, k));
    A = randn(stream, k); G = A * A' + k * eye(k);
    g = sqrt(diag(G));
    h.sd.(names{b}) = sd;
    correlation = G ./ (g * g');
    h.S.(names{b}) = diag(sd) * correlation * diag(sd);
    h.factor.(names{b}) = sd(:) .* chol(correlation, 'lower');
end
end
