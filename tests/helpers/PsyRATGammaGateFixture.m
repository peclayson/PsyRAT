classdef PsyRATGammaGateFixture
    %PSYRATGAMMAGATEFIXTURE Synthetic Gamma 15/16 results for tests/TestGammaDifftrtGate.m.
    %
    % A result built here has the layout a fitted result of analysis 15
    % (ic_diff_dynrel_trt) or 16 (ic_diff_dynrel_sserrvar_trt) has, and its
    % draws are known chain by chain:
    %
    %   - the per-draw fields are laid out as tests/TestGammaDifftrtSeam.m lays
    %     out its synthetic results (the layout psyrat_dynrel_summary reads);
    %     that file's builders are local functions and cannot be called from
    %     another class, so the layout is repeated here;
    %   - the draws live in a REAL bundled MatlabStan mcmc store inside the fit
    %     double tests/helpers/PsyRATFakeGammaFit, as in
    %     tests/TestGammaDifftrtCapture.m, and every stored field is the
    %     num2cell of MatlabStan's own permuted extract, which is what
    %     psyrat_computevarcomp stores;
    %   - psyrat_gamma_difftrt_capture is then run on that fit, so the draw
    %     index, its binding, the sampler arrays and the joint log-likelihood
    %     fields are the production records, not imitations.
    %
    % TWO SOURCES OF DRAWS (see tests/fixtures/gamma_difftrt_gate/
    % generate_gate_fixtures.R, which documents both).
    %   BASE. Every stored parameter starts as a positive affine map of an
    %   approximately standard normal stream from baseNormal, a Lehmer
    %   generator written with operations that IEEE 754 defines exactly, so
    %   that R reproduces the same doubles. The R generator verified that
    %   every stream passes every criterion of the gate at the 90%, 95% and
    %   99% widths; base_check.csv lets a test confirm that the streams
    %   generated here are those verified streams. What R did NOT verify is
    %   anything the calculators derive from the parameters.
    %   SPECIAL. Columns with a designed property (a heavy right tail, an
    %   autocorrelated chain, clustered extremes), read from
    %   special_draws.bin and planted unchanged as one stored parameter, with
    %   reference diagnostics from R package posterior in expected.csv.
    %
    % No random number generator of MATLAB is used for the draws. Creating a
    % MatlabStan mcmc store seeds the global stream (mcmc.m), so build saves
    % and restores it.

    properties (Constant)
        %Seeds of the base streams, one per stratum. They are the seeds the R
        %generator verified (manifest.json, base_generator.seeds).
        BaseSeeds = [20261101 20261201]
        %Number of streams drawn for each stratum.
        BaseStreams = 64
        %Chain grid of the special columns and the default of build.
        Iterations = 1000
        Chains = 4
        %Warmup iterations the fit double reports (it holds no warmup draws).
        Warmup = 500
        %THE DERIVED VECTORS OF exportDerived: calculator-derived quantities,
        %two per class, whose chain-ordered draws are written to the fixture
        %folder so that R can compute their reference diagnostics. Name and
        %class. The result they are taken from plants a heavy-tailed
        %occasion SD and an autocorrelated intercept (DerivedPlants), so the
        %vectors do not all pass.
        DerivedNames = {'surface.CES.reference.G','bounded'; ...
            'surface.CS.corner_2.D','bounded'; ...
            'varcomp.sigma_p,12(0)','signed'; ...
            'varcomp.sigma_o,12(0)','signed'; ...
            'varcomp.sigma^2_o_delta(0)','positive'; ...
            'varcomp.sigma^2_p_delta(0)','positive'}
        DerivedPlants = {'pos_heavy_mean','sd_occ',2; 'signed_ar1','b',1}
        DerivedSel = struct('CI',0.95,'ngrid',3,'reltype',3)
        %The per-draw fields psyrat_dynrel_summary reads for analyses 15/16.
        SummaryFields = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id', ...
            'sd_trl','sd_occ','sd_tid','sd_oid','sd_to','cor_t','cor_o', ...
            'cor_pt','cor_po','cor_ot','er_var_ss1','er_var_ss2'}
    end

    methods (Static)

        function [REL,truth] = build(varargin)
            %BUILD A synthetic Gamma 15/16 result with production capture records.
            % [REL,truth] = PsyRATGammaGateFixture.build(name,value,...)
            %
            % Options
            %  'Subject'   false (analysis 15) or true (analysis 16).
            %  'NDim'      1 or 2 moderators.
            %  'NStrata'   1 or 2.
            %  'Plant'     N-by-3 cell {special column, field, column}: the named
            %              column of special_draws.bin replaces that column of
            %              that stored field. For cor_id the column is [i j] and
            %              both (i,j) and (j,i) are set.
            %  'Override'  N-by-3 cell {field, column, values}: values is a
            %              draws-by-1 vector in chain-major order (all
            %              iterations of chain 1, then chain 2, ...) or a
            %              scalar. Applied after 'Plant'.
            %  'Stratum'   the stratum 'Plant' and 'Override' apply to (1).
            %  'NIter'     iterations per chain (1000). 'Plant' needs 1000,
            %              the length of the special columns. Other lengths
            %              exist for the corners of the precision kernel (an
            %              odd length; fewer than 12 iterations); the base
            %              streams were verified by R at 1000 only.
            %  'Drop'      names left out of the Stan store, for example
            %              {'energy__'} or {'joint_log_lik','joint_log_lik_event'}.
            %  'StoreUnpermuted'  true stores every field in chain order (the
            %              draws of chain 1, then chain 2, ...) instead of
            %              MatlabStan's permuted order, as a result would look
            %              whose stored order is not the one the index records.
            %
            % REL is the result. truth(s) describes stratum s:
            %   truth(s).niter, .nchains, .ndraws
            %   truth(s).fields.<name>   draws-by-... array in chain-major order
            %   truth(s).perm            MatlabStan's permutation: stored row k is
            %                            row perm(k) of the chain-major array
            p = inputParser;
            p.addParameter('Subject',false);
            p.addParameter('NDim',1);
            p.addParameter('NStrata',1);
            p.addParameter('Plant',cell(0,3));
            p.addParameter('Override',cell(0,3));
            p.addParameter('Stratum',1);
            p.addParameter('Drop',{});
            p.addParameter('StoreUnpermuted',false);
            p.addParameter('NIter',PsyRATGammaGateFixture.Iterations);
            p.parse(varargin{:});
            o = p.Results;
            niter = o.NIter;
            nchains = PsyRATGammaGateFixture.Chains;
            ndraws = niter * nchains;
            ndim = o.NDim;
            kdim = 2 * (2 * ndim - 1);   %two event columns per moderator term

            REL = struct('analysis','ic_diff_dynrel_trt','family','gamma', ...
                'gammascale',2,'ndim',ndim);
            if o.Subject
                REL.analysis = 'ic_diff_dynrel_sserrvar_trt';
            end
            if ndim == 1
                REL.dim_names = {'dim1'};
            else
                REL.dim_names = {'dim1','dim2'};
            end
            REL.out = struct();
            %Standardized moderator values of the three participants, per
            %stratum (the values of the seam tests' fixture). Stratum 1's
            %axes do not contain zero; stratum 2's do.
            dimz = {[-1.3 -0.8; 0.2 0.5; 1.1 1.4], [-1 -1; 0 0; 1 1]};
            truth = struct('niter',{},'nchains',{},'ndraws',{},'fields',{},'perm',{});

            for s = 1:o.NStrata
                F = PsyRATGammaGateFixture.baseFields(s,ndraws,kdim);
                if s == o.Stratum
                    F = PsyRATGammaGateFixture.applyPlants(F,o.Plant,niter,nchains);
                    F = PsyRATGammaGateFixture.applyOverrides(F,o.Override,ndraws,false);
                end
                %The program defines the total as the sum of the two events.
                F.joint_log_lik = F.joint_log_lik_event(:,1) + F.joint_log_lik_event(:,2);
                if s == o.Stratum
                    F = PsyRATGammaGateFixture.applyOverrides(F,o.Override,ndraws,true);
                end

                %One struct per chain, each field in iteration order.
                names = fieldnames(F);
                chains = cell(1,nchains);
                for c = 1:nchains
                    rows = (c - 1) * niter + (1:niter);
                    one = struct();
                    for k = 1:numel(names)
                        v = F.(names{k});
                        sz = size(v);
                        part = v(rows,:);
                        one.(names{k}) = reshape(part,[niter sz(2:end)]);
                    end
                    for d = reshape(o.Drop,1,[])
                        if isfield(one,d{1})
                            one = rmfield(one,d{1});
                        end
                    end
                    chains{c} = one;
                end
                [fit,m] = PsyRATGammaGateFixture.fitDouble(chains,s,niter,nchains);

                %Stored fields, as psyrat_computevarcomp stores them:
                %num2cell of the permuted extract.
                for f = PsyRATGammaGateFixture.SummaryFields
                    if o.StoreUnpermuted
                        stored = F.(f{1});
                    else
                        stored = fit.extract('pars',f{1}).(f{1});
                    end
                    REL.out.(f{1}){1,s} = num2cell(stored);
                end
                REL.out = psyrat_gamma_difftrt_capture(REL.out,fit,s);
                if o.StoreUnpermuted
                    %The capture took these two with the permuted extract;
                    %put them in the same (chain) order as everything else.
                    for f = {'joint_log_lik','joint_log_lik_event'}
                        if isfield(REL.out,f{1}) && ~isempty(REL.out.(f{1}){s})
                            REL.out.(f{1}){s} = F.(f{1});
                        end
                    end
                end

                z = dimz{s}(:,1:ndim);
                REL.out.dimz{s} = z;
                T = table([30;10;20],[2;3;1],z(:,1),'VariableNames',{'id','id2','z1'});
                if ndim == 2
                    T.z2 = z(:,2);
                end
                T.trls1 = [3;4;5];
                T.trls2 = [7;8;9];
                T.trls = [5;6;7];
                T.occs1 = 4 * ones(3,1);
                T.occs2 = 4 * ones(3,1);
                REL.out.ssinfo{s} = T;
                %A stored convergence table whose header holds the model
                %contract as the recorded fits hold it: structural entries of a
                %Cholesky factor and of a correlation diagonal, and proved
                %zeros of a covariance that their program reported.
                REL.out.conv.data{s} = PsyRATGammaGateFixture.convTable( ...
                    {'L_id[1,1]','L_id[1,2]','cor_id[1,1]', ...
                    'coefficient_conditional_covariance[1,3]'}, ...
                    {'coefficient_conditional_covariance[1,3]'});

                truth(s).niter = niter;
                truth(s).nchains = nchains;
                truth(s).ndraws = ndraws;
                truth(s).fields = F;
                truth(s).perm = reshape(double(m.permute_index),[],1);
            end
            labels = {'G1','G2'};
            REL.out.labels = labels(1:o.NStrata);
            REL.out.glabels = labels(1:o.NStrata);
            REL.out.elabels = {'A';'B'};
            ntrials = [5 6];
            ntrials_ev = [3 4; 7 8];
            nocc = [4 3];
            REL.out.ntrials = ntrials(1:o.NStrata);
            REL.out.ntrials_ev = ntrials_ev(:,1:o.NStrata);
            REL.out.nocc = nocc(1:o.NStrata);
        end

        function F = baseFields(s,ndraws,kdim)
            %Healthy draws of every Stan quantity of one stratum, each a
            %positive affine map of one base stream (see the class header).
            %Rows are draws in chain-major order.
            Z = PsyRATGammaGateFixture.baseNormal( ...
                PsyRATGammaGateFixture.BaseSeeds(s),ndraws, ...
                PsyRATGammaGateFixture.BaseStreams);
            h = 0.1 * (s - 1);   %strata differ
            mslope = [0.10 -0.05 0.06 0.04 -0.03 0.02];
            sslope = [0.08 -0.02 0.05 -0.04 0.03 0.01];
            F = struct();
            F.b = [1.2 + h, 1.0] + 0.05 * Z(:,1:2);
            F.b_sigma = [-0.3, -0.1 + h] + 0.03 * Z(:,3:4);
            F.b_dim = mslope(1:kdim) + 0.01 * Z(:,5:4 + kdim);
            F.b_sigma_dim = sslope(1:kdim) + 0.005 * Z(:,11:10 + kdim);
            %Standard deviations: center times (1 + 0.08 z), positive because
            %|z| is at most 6.
            F.sd_id = [0.25 + h, 0.30, 0.35, 0.40] .* (1 + 0.08 * Z(:,17:20));
            F.sd_trl = [0.10 0.12] .* (1 + 0.08 * Z(:,21:22));
            F.sd_occ = [0.15 0.18] .* (1 + 0.08 * Z(:,23:24));
            F.sd_tid = [0.08 0.07] .* (1 + 0.08 * Z(:,25:26));
            F.sd_oid = [0.09 0.10] .* (1 + 0.08 * Z(:,27:28));
            F.sd_to = [0.05 0.06] .* (1 + 0.08 * Z(:,29:30));
            F.cor_t = 0.30 + 0.04 * Z(:,31);
            F.cor_o = 0.20 + 0.04 * Z(:,32);
            F.cor_pt = 0.15 + 0.03 * Z(:,33);
            F.cor_po = -0.10 + 0.03 * Z(:,34);
            F.cor_ot = 0.25 + 0.04 * Z(:,35);
            %Person correlations: unit diagonal and off-diagonals small
            %enough that every draw is strictly diagonally dominant (the
            %absolute off-diagonals of a row sum to less than 1 even at
            %|z| = 6), and therefore a valid correlation matrix.
            pairs = [1 2; 1 3; 2 4; 3 4; 1 4; 2 3];
            center = [0.40 0.10 -0.10 0.20 0.05 -0.05];
            spread = [0.03 0.02 0.02 0.03 0.02 0.02];
            C = zeros(ndraws,4,4);
            for d = 1:4
                C(:,d,d) = 1;
            end
            for k = 1:size(pairs,1)
                v = center(k) + spread(k) * Z(:,35 + k);
                C(:,pairs(k,1),pairs(k,2)) = v;
                C(:,pairs(k,2),pairs(k,1)) = v;
            end
            F.cor_id = C;
            %Participant log residual SDs (analysis 16), three participants.
            %COLUMN k BELONGS TO THE PARTICIPANT WHOSE STAN INDEX id2 IS k,
            %not to row k of the participant table: the calculator reads
            %column idtable.id2(c) for table row c. With the table of build
            %(id 30, 10, 20 and id2 2, 3, 1), column 2 is participant 30.
            F.er_var_ss1 = [-0.4 -0.3 -0.2] + 0.02 * Z(:,42:44);
            F.er_var_ss2 = [-0.2 -0.1 0.0] + h + 0.02 * Z(:,45:47);
            F.joint_log_lik_event = [-1000 -1100] + 5 * Z(:,48:49);
            F.joint_log_lik = F.joint_log_lik_event(:,1) + F.joint_log_lik_event(:,2);
            %Occasion effects, matrix[NOCC,2] with NOCC = 2: draws-by-2-by-2.
            F.r_occ = reshape(0.01 * Z(:,50:53),ndraws,2,2);
            F.lp__ = -5000 + 3 * Z(:,54);
            %Sampler columns of a healthy run: independent energies (E-BFMI
            %near 2), tree depth 5 against a limit of 12, no divergence.
            F.energy__ = 5000 + 3 * Z(:,55);
            F.accept_stat__ = 0.90 + 0.01 * Z(:,56);
            F.treedepth__ = 5 * ones(ndraws,1);
            F.n_leapfrog__ = 31 * ones(ndraws,1);
            F.divergent__ = zeros(ndraws,1);
            F.stepsize__ = 0.05 * ones(ndraws,1);
        end

        function Z = baseNormal(seed,ndraws,nstreams)
            %BASENORMAL Approximately standard normal streams, reproducible in R.
            % A Lehmer generator, state <- mod(48271 * state, 2^31 - 1),
            % started at the seed. Every product is below 2^47, so it is exact
            % in a double. A uniform value is state / (2^31 - 1). One value of
            % Z is the sum of twelve consecutive uniforms minus six (variance
            % 12 * 1/12 = 1, range -6 to 6), accumulated from zero in the
            % order the uniforms are produced. Z is filled row by row: all
            % streams of draw 1, then all streams of draw 2. The same loop is
            % in generate_gate_fixtures.R (base_normal); the two must stay
            % identical statement for statement.
            persistent cache
            key = sprintf('%d_%d_%d',seed,ndraws,nstreams);
            if isstruct(cache) && isfield(cache,['k' key])
                Z = cache.(['k' key]);
                return
            end
            modulus = 2147483647;
            multiplier = 48271;
            state = seed;
            Z = zeros(ndraws,nstreams);
            for t = 1:ndraws
                for j = 1:nstreams
                    acc = 0;
                    for r = 1:12
                        state = mod(multiplier * state,modulus);
                        acc = acc + state / modulus;
                    end
                    Z(t,j) = acc - 6;
                end
            end
            if ~isstruct(cache)
                cache = struct();
            end
            cache.(['k' key]) = Z;
        end

        function v = plantedSdTo(kind,stratum,column)
            %PLANTEDSDTO A planted column of the trial-by-occasion SD sd_to.
            % v = PsyRATGammaGateFixture.plantedSdTo(kind,stratum,column)
            % is draws-by-1 in chain-major order, ready for the 'Override'
            % option of build: {'sd_to',column,v}. KIND 'crossing' gives
            % crossingColumn (the tail-k rule is not met, every other
            % criterion is); 'tied' gives tiedTailColumn (k cannot be
            % estimated, every other criterion is met). Both keep the ranks
            % of the healthy column of that stratum and event, which are
            % the ranks of a base stream R verified, and both are built
            % around that column's center (0.05 for event 1, 0.06 for event
            % 2, as in baseFields). The gate row of the planted parameter
            % is varcomp.s_io,<column>.
            n = PsyRATGammaGateFixture.Iterations * PsyRATGammaGateFixture.Chains;
            F = PsyRATGammaGateFixture.baseFields(stratum,n,2);
            centers = [0.05 0.06];
            x0 = F.sd_to(:,column);
            switch kind
                case 'crossing'
                    v = PsyRATGammaGateFixture.crossingColumn(x0,centers(column));
                case 'tied'
                    v = PsyRATGammaGateFixture.tiedTailColumn(x0,centers(column));
                otherwise
                    error('PsyRATGammaGateFixture:planted','Unknown planted column %s.',kind);
            end
        end

        function v = crossingColumn(x0,center)
            %CROSSINGCOLUMN A positive column whose ONLY unmet criterion is the tail-k rule.
            % v = PsyRATGammaGateFixture.crossingColumn(x0,center)
            %
            % For the owner ruling of 2026-11-20 on a tail-k crossing (a
            % crossing marks the quantity and does not fail the gate), a test
            % needs a stored positive parameter whose estimated right-tail k
            % is far above 0.5 while every other criterion passes, AND whose
            % heavy tail does not reach the quantities the calculators derive
            % from it. This column has both properties by construction.
            %
            %  x0      a healthy column of the fixture, draws-by-1 in
            %          chain-major order (for example
            %          truth(1).fields.sd_to(:,1)). Only its RANKS are used.
            %  center  the value the column is built around (for sd_to, 0.05
            %          for event 1 and 0.06 for event 2).
            %
            % The draw of rank i (1 is the smallest, n the largest) is
            %     center * (1 + (0.01 / (2 * n)) * n / (n - i + 0.5)).
            % n / (n - i + 0.5) is the quantile grid of a Pareto distribution
            % with shape k = 1, from about 1 to 2 * n, so the whole column
            % lies between center and 1.01 * center.
            %  - THE TAIL. k does not change under a positive affine map, so
            %    the column has the tail of that grid, k near 1, however
            %    small its spread is.
            %  - EVERYTHING ELSE. R-hat, bulk and tail effective sample size
            %    and the endpoint indicators depend on the ranks alone, and
            %    the ranks are those of x0, a base stream that R verified.
            %  - THE DERIVED QUANTITIES. The column moves by at most 1% of
            %    its value, far less than the other parameters move, so no
            %    derived quantity inherits its tail.
            % Every operation is exactly rounded (no power, no logarithm), so
            % R reproduces the same doubles. Reference, R package posterior
            % 1.6.0, computed for x0 = sd_to(:,1) of both base seeds with
            % center 0.05 (scratch check of unit 5b, check_planted_vectors.R,
            % kept with the release evidence and not in the repository):
            % right-tail k 0.96428 (stratum 1) and 0.96496 (stratum 2);
            % R-hat below 1.001; bulk, tail and mean effective sample sizes
            % above 3,700; indicator effective sample sizes above 3,400 at
            % the 90%, 95% and 99% endpoints; standard error below 2% of
            % the SD and below 0.001% of the mean.
            n = numel(x0);
            assert(n == PsyRATGammaGateFixture.Iterations * PsyRATGammaGateFixture.Chains && ...
                numel(unique(x0)) == n, ...
                'crossingColumn needs the default chain grid and a column without ties.');
            [~,order] = sort(x0(:));
            g = n ./ (n - (1:n)' + 0.5);
            v = zeros(n,1);
            v(order) = center * (1 + (0.01 / (2 * n)) * g);
        end

        function v = tiedTailColumn(x0,center)
            %TIEDTAILCOLUMN A positive column whose tail k CANNOT BE ESTIMATED, and that passes every other criterion.
            % v = PsyRATGammaGateFixture.tiedTailColumn(x0,center)
            %
            % The companion of crossingColumn for the other case of the same
            % ruling: "or whose k cannot be estimated". x0 and center as
            % there; only the ranks of x0 are used. The draw of rank i is
            %     center * (1 + 0.01 * w(i)),   w(i) = i / n,
            % except that ranks 3501 to 3900 (of 4000) all take the value of
            % rank 3501. The 100 largest draws stay distinct.
            %  - WHY k IS UNAVAILABLE. The tail fit uses about the 190
            %    largest draws (psyrat_pareto_khat: ceil(3 * sqrt(n / r_eff))
            %    of them). The cutoff, the largest draw below the tail, is
            %    then one of the tied draws, and so is the lower part of the
            %    tail: more than a quarter of the exceedances are exactly
            %    zero, the likelihood profile is undefined, and the function
            %    returns NaN ('degenerate_tail_fit'). That holds for every
            %    tail length from 134 to 499, which is every relative
            %    efficiency from 0.145 to 2 (the reference run had 0.94 and
            %    0.92).
            %  - WHY NOTHING ELSE FAILS. Fewer than 2.5% of the draws lie
            %    above the tied block and more than 2.5% below it, so the 5%
            %    and 95% quantiles of the tail effective sample size and the
            %    endpoints of a 90%, 95% or 99% interval all give indicators
            %    that are not constant.
            % Reference (the same scratch check as crossingColumn; R package
            % posterior 1.6.0, which returns Inf where the toolbox returns
            % NaN): k not estimable for both base seeds, with 96 and 98 of
            % 196 and 198 tail draws tied with the cutoff; every other
            % criterion passes with the margins listed there.
            n = numel(x0);
            assert(n == PsyRATGammaGateFixture.Iterations * PsyRATGammaGateFixture.Chains && ...
                numel(unique(x0)) == n, ...
                'tiedTailColumn needs the default chain grid and a column without ties.');
            [~,order] = sort(x0(:));
            w = (1:n)' / n;
            w(3501:3900) = 3501 / n;
            v = zeros(n,1);
            v(order) = center * (1 + 0.01 * w);
        end

        function x = special(name)
            %SPECIAL One column of special_draws.bin, iterations by chains.
            folder = PsyRATGammaGateFixture.fixtureFolder();
            cols = readtable(fullfile(folder,'columns.csv'),'TextType','char');
            k = find(strcmp(cols.name,name));
            assert(isscalar(k),'Special column not found or not unique: %s',name);
            rows = cols.iterations(k);
            chains = cols.chains(k);
            assert(rows == PsyRATGammaGateFixture.Iterations && ...
                chains == PsyRATGammaGateFixture.Chains, ...
                'Special column %s has an unexpected chain grid.',name);
            fid = fopen(fullfile(folder,'special_draws.bin'),'rb','ieee-le');
            assert(fid > 0,'Cannot open special_draws.bin.');
            closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
            %float64, little endian, column major; columns in file order.
            offset = (cols.index(k) - 1) * rows * chains * 8;
            status = fseek(fid,offset,'bof');
            assert(status == 0,'Cannot seek in special_draws.bin.');
            x = fread(fid,[rows chains],'double');
            assert(isequal(size(x),[rows chains]),'special_draws.bin is truncated.');
        end

        function T = expected()
            %EXPECTED The reference values of R package posterior, one row
            %per special column and interval width.
            T = readtable(fullfile(PsyRATGammaGateFixture.fixtureFolder(), ...
                'expected.csv'),'TextType','char');
        end

        function r = expectedRow(name,ci)
            %EXPECTEDROW The row of expected.csv for one column and width.
            T = PsyRATGammaGateFixture.expected();
            k = find(strcmp(T.name,name) & abs(T.ci - ci) < 1e-9);
            assert(isscalar(k),'No unique expected row for %s at %g.',name,ci);
            r = T(k,:);
        end

        function T = baseCheck()
            %BASECHECK First value, last value and sum of every base stream,
            %as R computed them.
            T = readtable(fullfile(PsyRATGammaGateFixture.fixtureFolder(), ...
                'base_check.csv'),'TextType','char');
        end

        function conv = convTable(names,zeroNames)
            %CONVTABLE A stored convergence table whose header carries a
            %model-contract record: NAMES are the permitted constants, and
            %ZERONAMES the zeros proved for a reported covariance, as in results
            %saved before the change of coordinates of December 2026 (such a
            %record also lists them among the permitted constants).
            names = reshape(names,1,[]);
            zeroNames = reshape(zeroNames,1,[]);
            status = 'assessed_no_structural_zeros';
            if ~isempty(zeroNames)
                status = 'assessed_structural_zeros';
            end
            meta = struct('schema','psyrat_diagnostics/1','format','csv', ...
                'precision_significant_digits',8,'degraded',false, ...
                'degradation_reason','','permitted_constants',{names}, ...
                'constant_reasons',{repmat({'synthetic'},1,numel(names))}, ...
                'contract_status','available_bounded_rules','expected_names',{{}});
            meta.gamma_difftrt_covariance_zeros = struct( ...
                'schema','psyrat_gamma_difftrt_covariance_zero/1', ...
                'status',status,'names',{zeroNames});
            conv = cell(2,8);
            conv(1,1:3) = {'name','n_eff','r_hat'};
            conv{1,4} = 0;
            conv(1,5:7) = {'ess_bulk','ess_tail','mcse_mean'};
            conv{1,8} = meta;
            conv(2,1:6) = {'lp__',4000,1.0,4000,4000,0.05};
        end

        function [X,classes] = derivedVectors(REL,s,names,sel)
            %DERIVEDVECTORS Chain-ordered draws of named seam quantities.
            % X is iterations by chains by numel(names): the per-draw vector
            % of each named record of psyrat_gamma_difftrt_reported_draws
            % for stratum s, brought from the stored order into chain order
            % with the stratum's own index record and binding, by the
            % low-level function the gate uses. classes holds the seam's
            % class of each. Errors if the seam is not ok or a name is
            % missing: this is a fixture tool, not a gate.
            Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel);
            assert(isscalar(Q) && Q.seam_ok,'The seam is not ok: %s', ...
                strjoin(Q.reasons,' | '));
            all_names = {Q.quantities.name};
            M = zeros(Q.ndraws,numel(names));
            classes = cell(1,numel(names));
            for k = 1:numel(names)
                hit = find(strcmp(all_names,names{k}));
                assert(isscalar(hit),'Seam quantity not found: %s',names{k});
                M(:,k) = Q.quantities(hit).draws(:);
                classes{k} = Q.quantities(hit).class;
            end
            binding = struct('stratum',s);
            binding.order_source = REL.out.b{s};
            [X,ok,why] = psyrat_gamma_difftrt_chainorder(M,REL.out.draw_index{s},binding);
            assert(ok,'Chain order refused: %s',why);
        end

        function files = exportDerived(folder)
            %EXPORTDERIVED Write the derived vectors for the R reference.
            % PsyRATGammaGateFixture.exportDerived() is a DEVELOPMENT STEP,
            % run once in MATLAB whenever the calculators, the seam or the
            % fixture change. It builds the synthetic analysis-15 result with
            % DerivedPlants, takes the chain-ordered per-draw vectors of the
            % quantities in DerivedNames through derivedVectors, and writes
            % into the fixture folder (or FOLDER):
            %   derived_draws.bin    float64, little endian, column major:
            %                        iterations by chains by quantities
            %   derived_columns.csv  index, name, class, iterations, chains
            % Then, outside MATLAB:
            %   Rscript tests/fixtures/gamma_difftrt_gate/generate_derived_reference.R
            % reads those two files and writes derived_expected.csv, the
            % reference diagnostics of R package posterior for each vector.
            % The test compares the gate's table with them, and compares the
            % vectors it recomputes with derived_draws.bin, so a stale export
            % is noticed. Needs the bundled MatlabStan on the path (build).
            % WHAT THIS VALIDATES: the gate's handling of calculator-derived
            % vectors and the precision kernel on them. It does not validate
            % the calculators: R is given their output.
            if nargin < 1
                folder = PsyRATGammaGateFixture.fixtureFolder();
            end
            REL = PsyRATGammaGateFixture.build('Plant',PsyRATGammaGateFixture.DerivedPlants);
            names = PsyRATGammaGateFixture.DerivedNames(:,1);
            [X,classes] = PsyRATGammaGateFixture.derivedVectors(REL,1,names, ...
                PsyRATGammaGateFixture.DerivedSel);
            assert(isequal(reshape(classes,[],1),PsyRATGammaGateFixture.DerivedNames(:,2)), ...
                'A derived quantity changed class.');
            assert(all(isfinite(X(:))),'A derived vector holds a nonfinite draw.');
            files = {fullfile(folder,'derived_draws.bin'), ...
                fullfile(folder,'derived_columns.csv')};
            fid = fopen(files{1},'wb','ieee-le');
            assert(fid > 0,'Cannot write %s',files{1});
            closer = onCleanup(@() fclose(fid));
            count = fwrite(fid,X,'double');
            clear closer;
            assert(count == numel(X),'derived_draws.bin was not written in full.');
            index = (1:numel(names))';
            iterations = repmat(size(X,1),numel(names),1);
            chains = repmat(size(X,2),numel(names),1);
            T = table(index,reshape(names,[],1),reshape(classes,[],1),iterations,chains, ...
                'VariableNames',{'index','name','class','iterations','chains'});
            writetable(T,files{2},'QuoteStrings',true);
        end

        function X = derivedStored()
            %DERIVEDSTORED The exported vectors as stored in derived_draws.bin,
            %iterations by chains by quantities.
            folder = PsyRATGammaGateFixture.fixtureFolder();
            cols = readtable(fullfile(folder,'derived_columns.csv'),'TextType','char');
            dims = [cols.iterations(1) cols.chains(1) height(cols)];
            fid = fopen(fullfile(folder,'derived_draws.bin'),'rb','ieee-le');
            assert(fid > 0,'Cannot open derived_draws.bin.');
            closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
            X = fread(fid,prod(dims),'double');
            assert(numel(X) == prod(dims),'derived_draws.bin is truncated.');
            X = reshape(X,dims);
        end

        function T = derivedExpected()
            %DERIVEDEXPECTED The R reference for the exported vectors.
            T = readtable(fullfile(PsyRATGammaGateFixture.fixtureFolder(), ...
                'derived_expected.csv'),'TextType','char');
        end

        function x = chainMatrix(truth,s,field,column)
            %CHAINMATRIX One column of a field as iterations by chains, in
            %chain order. For cor_id the column is [i j].
            F = truth(s).fields.(field);
            if numel(column) == 2
                v = F(:,column(1),column(2));
            else
                v = F(:,column);
            end
            x = reshape(v,truth(s).niter,truth(s).nchains);
        end

        function folder = fixtureFolder()
            %tests/fixtures/gamma_difftrt_gate, located from this file.
            here = fileparts(mfilename('fullpath'));          %tests/helpers
            folder = fullfile(fileparts(here),'fixtures','gamma_difftrt_gate');
        end
    end

    methods (Static, Access = private)

        function F = applyPlants(F,plant,niter,nchains)
            %Replace stored columns by special columns (chain-major order:
            %the column-major reading of an iterations-by-chains matrix).
            for k = 1:size(plant,1)
                x = PsyRATGammaGateFixture.special(plant{k,1});
                assert(isequal(size(x),[niter nchains]), ...
                    'Special column %s does not fit the chain grid.',plant{k,1});
                F = PsyRATGammaGateFixture.setColumn(F,plant{k,2},plant{k,3},x(:));
            end
        end

        function F = applyOverrides(F,override,ndraws,total)
            %Set columns to supplied values. The joint log likelihood is a
            %sum formed after the other fields, so its overrides are applied
            %in a second pass (total true); every other field in the first.
            for k = 1:size(override,1)
                is_total = strcmp(override{k,1},'joint_log_lik');
                if is_total ~= total
                    continue
                end
                v = override{k,3};
                if isscalar(v)
                    v = repmat(v,ndraws,1);
                end
                assert(numel(v) == ndraws,'Override values must be draws-by-1.');
                F = PsyRATGammaGateFixture.setColumn(F,override{k,1},override{k,2},v(:));
            end
        end

        function F = setColumn(F,field,column,v)
            if strcmp(field,'cor_id')
                assert(numel(column) == 2,'cor_id needs a [row column] pair.');
                F.cor_id(:,column(1),column(2)) = v;
                F.cor_id(:,column(2),column(1)) = v;
            else
                F.(field)(:,column) = v;
            end
        end

        function [fit,m] = fitDouble(chains,s,niter,nchains)
            %A fit double whose draws live in a real MatlabStan mcmc store
            %(append_helper with per-chain arrays, as in
            %tests/TestGammaDifftrtCapture.m). mcmc(seed) calls rng(seed) and
            %does not restore the stream (mcmc.m), so the caller's stream is
            %saved and restored here.
            saved = rng;
            restore = onCleanup(@() rng(saved));
            m = mcmc(4242 + s);
            m.append_helper('samples',[chains{:}],1);
            clear restore;
            m.user_data = arrayfun(@(c) PsyRATGammaGateFixture.headerText(c,niter), ...
                1:nchains,'UniformOutput',false);

            fit = PsyRATFakeGammaFit();
            fit.Store = m;
            %The sampler arguments, in the places psyrat_gamma_difftrt_capture
            %reads them (its local_args). They echo the header text below.
            params = struct();
            params.sample = struct('num_samples',niter, ...
                'num_warmup',PsyRATGammaGateFixture.Warmup, ...
                'thin',1,'adapt',struct('delta',0.95), ...
                'hmc',struct('nuts',struct('max_depth',12),'metric','diag_e'));
            params.random = struct('seed',12345);
            params.data = struct('file','temp.data.R');
            data = struct('NOBS',120,'NSUB',3,'NOCC',2,'NOID',6);
            fit.model = struct('params',params,'init',0.1,'chains',nchains, ...
                'threads_per_chain',1,'data',data);
        end

        function text = headerText(c,niter)
            %The header MatlabStan keeps for chain c (read_stan_csv): CmdStan's
            %argument echo as '# key = value' lines, then the four adaptation
            %lines. The echoed values equal the model arguments of fitDouble,
            %so the capture's echo cross-check finds no disagreement.
            lines = {'# stan_version_major = 2','# stan_version_minor = 38', ...
                '# stan_version_patch = 0','# model = gamma_difftrt_model', ...
                '# method = sample (Default)','#   sample', ...
                sprintf('#     num_samples = %d',niter), ...
                sprintf('#     num_warmup = %d',PsyRATGammaGateFixture.Warmup), ...
                '#     save_warmup = false (Default)','#     thin = 1 (Default)', ...
                '#     adapt','#       engaged = true (Default)', ...
                '#       delta = 0.95','#     algorithm = hmc (Default)','#       hmc', ...
                '#         engine = nuts (Default)','#           nuts', ...
                '#             max_depth = 12','#         metric = diag_e (Default)', ...
                '#         stepsize = 1 (Default)',sprintf('# id = %d',c),'# data', ...
                '#   file = temp.data.R','# init = 0.1','# random','#   seed = 12345', ...
                '# output',sprintf('#   file = output-%d.csv',c), ...
                '# num_threads = 1 (Default)','# Adaptation terminated', ...
                '# Step size = 0.05','# Diagonal elements of inverse mass matrix:', ...
                '# 0.507'};
            text = sprintf('%s\n',lines{:});
        end
    end
end
