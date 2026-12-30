classdef PsyRATGamma1516Generator
    % Data generator for the validation of the Gamma location-scale
    % two-occasion dynamic models (analyses 15 and 16), ruling R4.
    %
    % Why this exists. Simulation-based calibration (Draft 7 of the R4 rules,
    % section 5) needs, for each dataset, every random effect of the model
    % drawn from its prior given the hyperparameters, single-trial scores
    % drawn from the Gamma likelihood, and the joint log likelihood at the
    % generating values (a ranked quantity; Draft 7, lines 332 to 335 and
    % 408). Section 3, item 10, of the draft lists what the generator must
    % add to the existing one: unequal trial counts, lognormal scores as an
    % option, and that log likelihood. The existing generator,
    % PsyRATGammaDynamicTwoFacetRecovery.simulate, is not edited, so that
    % historical datasets stay reproducible; this class is a separate file.
    %
    % Independence. Nothing here calls a psyrat_* production function. The
    % Gamma draws come from PsyRATGamma1516Prior.gammaUnit, a test helper.
    %
    % ------------------------------------------------------------------------
    % The model (as the Stan program of the recorded fits parameterizes it)
    % ------------------------------------------------------------------------
    % Program lines below: tests/fixtures/gamma_difftrt/cell_program.stan.
    % For event e (1 or 2), participant p, occasion o, and trial t:
    %
    %   log mu(e, p, o, t) = b(e) + x_p * b_dim(., e)
    %                      + person(p, e) + occasion(o, e) + trial(t, e)
    %                      + personOccasion(p, o, e) + personTrial(p, t, e)
    %                      + trialOccasion(t, o, e)
    %   log sigma(e, p)    = b_sigma(e) + x_p * b_sigma_dim(., e) + person(p, e + 2)
    %   score ~ Gamma(shape = (mu / sigma)^2, rate = mu / sigma^2)
    %
    % (lines 426 to 449 and 490: nu = 2 * (mu / sigma)^2 and
    % gamma_lpdf(meas | nu / 2, (nu / 2) / mu)). The second Gamma argument is
    % the RATE, so a score has conditional mean mu and conditional SD sigma.
    % Moderators enter both submodels; random effects other than the person
    % effect enter the log mean only.
    %
    % Index sharing, as production builds the indices
    % (psyrat_computevarcomp.m, lines 7232 to 7244): rows are sorted by
    % participant, occasion, and event, and the trial index of a row is its
    % position within its participant-by-occasion-by-event cell. Trial level t
    % is therefore shared by all participants, all occasions, and both events;
    % a cell with n trials uses levels 1 to n. The number of trial levels is
    % the largest cell count of the design. This generator writes rows in
    % that order, with zero-padded labels that sort in numeric order, so that
    % row position gives production the generator's own trial index.
    %
    % ------------------------------------------------------------------------
    % How scores reach CmdStan, and why they are rounded here
    % ------------------------------------------------------------------------
    % Production passes the score column to MatlabStan as the field 'meas' of
    % the Stan data struct (psyrat_computevarcomp.m, line 7325; the call to
    % stan is at line 23508 inside psyrat_run_stan; line numbers of that file
    % in this header are as of commit ca1eb77 of the branch
    % feature/gamma1516-qualification). The bundled MatlabStan
    % writes that struct as an R dump (StanModel.m, line 734, calling
    % +mstan/rdump.m), and rdump prints a vector with the format '%d' unless
    % an element exceeds the largest 32-bit integer (rdump.m, lines 20 to 27).
    % MATLAB prints a non-integer double under '%d' in '%e' form, which has
    % seven significant digits. Production relies on the same fact for the
    % intercept prior centers (psyrat_gamma_difftrt_centers.m, lines 33 to 35
    % and 107 to 113). The scores that CmdStan fits are therefore the
    % generated scores rounded to seven significant digits. Draft 7, lines
    % 368 to 370, rules that the generator rounds the same way and that the
    % log likelihood is that of the rounded scores. asTransmitted applies the
    % writer's rule; a test compares it with the bundled writer itself.
    %
    % ------------------------------------------------------------------------
    % Moderators and the seven-digit writer
    % ------------------------------------------------------------------------
    % The moderator columns pass through the same writer as the scores (they
    % are the vector Xdim_vec of the Stan data), so CmdStan receives them with
    % seven significant digits, after production has standardized them again.
    % The table and the truth of this generator hold the moderators unrounded.
    % The difference is immaterial and is not modeled: rounding a moderator
    % value z moves a log mean by at most |coefficient| * |z| * 5e-7 (7.5e-7
    % for a coefficient of 0.5 at |z| = 3), which is on the order of 1e-5 in
    % the log likelihood of 100,000 scores. The statement "the log likelihood
    % is that of the rounded scores" therefore holds for the scores only. A
    % test measures the size of the effect on one dataset.
    %
    % ------------------------------------------------------------------------
    % Refusal depends on the data only
    % ------------------------------------------------------------------------
    % A dataset is marked refused if a transmitted score is not finite or not
    % positive (Draft 7, lines 383 to 384), or is positive but below the
    % smallest normal double, realmin (owner's ruling of 2026-11-27, item 3:
    % CmdStan's data reader rejects such a value as "beyond numeric range",
    % so no chain could run; realmin itself is accepted). refusalOfScores
    % holds the rule. The mark is a function of the
    % scores alone, never of the parameters, so that simulation-based
    % calibration stays valid on the datasets that are kept. If the Gamma
    % shape or rate of a row is not a finite positive number (which needs a
    % log mean or log SD beyond the range of a double and is not reachable
    % under either prior), the score of that row is defined as NaN; the
    % dataset is then refused by the same rule, with a reason that names the
    % cause, and no error is raised. A refused dataset is returned so that a
    % campaign can count it. truth.summary reports, for every dataset, what
    % a pilot needs to describe extreme draws: the smallest and largest
    % score, whether any score is zero, not finite, or positive and below
    % realmin, the number of rows
    % that cause a refusal, and the range of the Gamma shape over rows.
    %
    % ------------------------------------------------------------------------
    % Streams and reproducibility
    % ------------------------------------------------------------------------
    % Every random number comes from an explicit RandStream object of the
    % generator 'mrg32k3a'. The global stream is never read or changed. The
    % random numbers have four roles, each with a stream of its own: 'design'
    % (moderator values and, where the design draws them, trial counts),
    % 'hyperparameters' and 'effects' (the two streams of the parameter side;
    % separate, so that the realized effects do not depend on how many
    % candidates the prior sampler rejected), and 'data' (scores).
    %
    % A design is shared; parameters and scores are not. The specification
    % (R4_SPEC_CONSOLIDATED.md, section 5) states that "Moderator values are
    % drawn once per design and are constants of the design" (line 1011),
    % gives each of the arms S1 to S3 one design for all of its datasets
    % (table at lines 1015 to 1017; for S3 "trials per cell drawn once with
    % the design"; "the three small designs", line 1173), and defines S4 as
    % "the eight designs of section 6, three datasets each" (line 1018;
    % "Eight cells, three datasets each", line 1200). So the design stream
    % belongs to a DESIGN (an arm or a cell), and the other three streams
    % belong to a DATASET: every dataset of an arm or cell uses the one
    % design of that arm or cell and has its own hyperparameters, effects,
    % and scores.
    %
    % For the validation campaign use campaignDesign and campaignStreams.
    % Both take ONE master seed and return members of one stream family
    % created with a fixed number of streams (campaignLayout):
    %   campaignDesign(masterSeed, phase, name)      the design of an arm or
    %                                                cell, from the design
    %                                                stream of that phase
    %                                                and design
    %   campaignStreams(masterSeed, phase, dataset)  the hyperparameter,
    %                                                effect, and data
    %                                                streams of one dataset
    %   campaignDataset(masterSeed, phase, name, dataset, spec)
    %                                                both steps and the
    %                                                simulation in one call,
    %                                                from identifiers alone
    % No result holds a stream object or a stream state. A design and a
    % truth record the identifiers of their streams (generator, seed, number
    % of streams, stream index, and for the campaign the phase and the
    % design or dataset index), and every entry point that takes
    % identifiers creates its streams anew, at their start. A RandStream
    % object is advanced by use; simulateFromStreams therefore refuses a
    % set of streams that has been used. Placeholders in records are never
    % NaN (NaN is not equal to NaN), so that two designs with the same
    % content, and two truths of datasets that are not refused, are equal
    % under isequal. A refused dataset holds NaN where a score or the log
    % likelihood is undefined; compare such results with isequaln.
    %
    % MATLAB documents that streams of the same generator type created with
    % the same seed and the same number of streams, and with different stream
    % indices, are independent even when created in separate calls
    % (RandStream.create). Every design and every dataset role of every
    % phase has its own index (campaignStreamIndex, a one-to-one map), so
    % the independence of all streams of a campaign rests on that documented
    % guarantee. Streams created from DIFFERENT seeds are outside it, and
    % seeds derived by hashing can collide; neither arises with one master
    % seed.
    %
    % makeStream(role, seed) is the small-scale form used by the tests and by
    % simulate: the four roles of one seed are four members of a family of
    % four streams, so they are independent of one another, but two calls
    % with different seeds are not covered by the documented guarantee.
    %
    % Determinism holds within one MATLAB release and platform. Elementary
    % functions (exp, gammaln) may differ in the last bit between releases,
    % and rounding to seven digits can then change a digit with a probability
    % of about 1e-9 per score. The truth therefore records the MATLAB release
    % and a SHA-256 hash of the generated table (tableHash), so that a later
    % regeneration can be compared with the table that was fitted.
    %
    % ------------------------------------------------------------------------
    % Readings where the specification is silent
    % ------------------------------------------------------------------------
    % Draft 7 does not fix the following points. Each is a READING made in
    % this generator (or, for 7 and 8, in PsyRATGamma1516Prior), not a rule
    % of the specification. They were accepted on 2026-11-19 and are to be
    % recorded in the pre-check record of the validation specification.
    %   1. Occasion missed in three-occasion designs (arm S2, cell
    %      three_missing): the last occasion. 'cycle' and an occasion number
    %      are available as options of the constructors.
    %   2. Participants who miss an occasion: the last ones (the last 5 of 24
    %      in S2 and S3 as the draft says; the last 16 of 80 and 12 of 60 in
    %      the cells 'missing' and 'three_missing').
    %   3. Event numbering where the two events differ: event 1 is the rarer
    %      or smaller one (25 to 75 trials in S3; median 49 in the reference
    %      counts; 50 of "50 / 100").
    %   4. Trial counts of arm S3: uniform on the integers of each interval,
    %      drawn independently for every participant-by-occasion cell.
    %   5. Reference counts: the two events are drawn independently; the
    %      between-occasion factor is lognormal with median 1 (not mean 1),
    %      independent over occasions and events; a count is rounded to the
    %      nearest integer after the factor is applied and is at least 1.
    %   6. Number of moderators where the draft does not state it (stage D1
    %      and every cell other than 'two_moderators'): one.
    %   7. Fixed intercept prior centers: the six-digit literals 1.70475 and
    %      0.606136 that the program text carried before ruling R2, one value
    %      per submodel for both events (PsyRATGamma1516Prior.fixedCenters).
    %   8. "Intercept SDs 0.25" of the realistic-region priors: applied to the
    %      intercepts of both submodels (PsyRATGamma1516Prior.realisticSpec).
    %   9. Moderators: standardized with the sample SD (divisor n - 1), and
    %      the product term of two moderators is not standardized again; both
    %      as production does.
    % Readings 10 and 11 were added on 2026-11-19 with the shared designs
    % (second statistical review, finding F1). They concern the consolidated
    % specification (R4_SPEC_CONSOLIDATED.md) and are NOT yet accepted.
    %  10. A design belongs to a phase. The specification says that designs
    %      are drawn once (lines 1011 to 1018), that the pilot runs "on seeds
    %      not used later" (line 744; "Pilot seeds are not used later", line
    %      1554), and that a voided stage "is run again with the second seed
    %      set" (line 1635). It does not say whether the pilot or a restart
    %      keeps the moderator values and trial counts of the scored
    %      designs. Reading: they do not. The design stream is identified by
    %      the phase and the design, so the pilot and a restart draw their
    %      own designs, and simulateFromStreams refuses a design of another
    %      phase.
    %  11. Stage D1 ("Two simulated datasets with 151 participants, two
    %      occasions, and reference counts", line 1401): the specification
    %      does not say whether the two datasets share moderator values and
    %      trial counts. Reading: they do, by the general rule of line 1011;
    %      'reference_size' is one design of the catalogue. The same holds
    %      for the three lognormal datasets of P6 ("Three datasets of the
    %      small cell", line 1276), which use the design of the cell
    %      'small'.
    %
    % MATLAB functions used: base MATLAB only (RandStream, randn, rand, randi,
    % interp1, gammaln, chol, table, sprintf, sscanf, version, typecast) and,
    % for tableHash, java.security.MessageDigest of the Java runtime that
    % MATLAB starts by default.

    methods (Static)

        %==================================================================
        % Streams
        %==================================================================
        function stream = makeStream(role, seed)
            % The stream of one role for one seed (tests and small-scale use;
            % the campaign uses campaignDesign and campaignStreams).
            %   role  'design', 'hyperparameters', 'effects', or 'data'
            %   seed  integer from 0 to 2^32 - 1
            % The four roles of one seed are the four members of one family of
            % streams and are independent of one another by MATLAB's
            % documented guarantee. Streams of different seeds are not
            % covered by that guarantee.
            roles = PsyRATGamma1516Generator.streamRoles();
            index = find(strcmp(role, roles));
            assert(isscalar(index), 'PsyRATGamma1516Generator:role', ...
                'The stream role must be design, hyperparameters, effects, or data.');
            localCheckSeed(seed);
            stream = RandStream.create('mrg32k3a', 'NumStreams', numel(roles), 'StreamIndices', index, 'Seed', seed);
        end

        function roles = streamRoles()
            % The four roles of a dataset's random numbers, in the order that
            % numbers their streams.
            roles = {'design', 'hyperparameters', 'effects', 'data'};
        end

        function layout = campaignLayout()
            % The fixed layout of the stream family of a validation campaign.
            %
            %   generator         'mrg32k3a' (supports multiple independent streams)
            %   phases            'pilot' (unscored pilot, Draft 7 check 4),
            %                     'scored' (every scored stage), 'restart' (the
            %                     second set that the freeze record keeps for
            %                     one restart, Draft 7 lines 263 to 264), and
            %                     'development' (engineering runs and tests)
            %   datasetsPerPhase  100,000: dataset indices 1 to 100,000 exist in
            %                     every phase. R4 generates fewer than 600
            %                     datasets in any phase, so the campaign's own
            %                     table can give each arm a block of indices.
            %   designsPerPhase   100,000: design indices 1 to 100,000 exist in
            %                     every phase. Indices 1 to 12 are the named
            %                     designs of designNames; the others are free
            %                     for designs that the campaign's table defines
            %                     (for example the third design of check A2).
            %   designNames       the designs of ruling R4 that this helper
            %                     constructs, in the order that numbers them:
            %                     the arms S1, S2, S3 (indices 1 to 3), the
            %                     eight cells of section 6 in the order of
            %                     realisticCellNames (4 to 11), and the design
            %                     of stage D1, 'reference_size' (12)
            %   roles             the four roles of streamRoles
            %   numStreams        4 phases x 100,000 positions x 4 roles =
            %                     1,600,000. This number is part of the
            %                     definition of every stream: MATLAB's guarantee
            %                     of independence applies to streams created
            %                     with the same seed AND the same number of
            %                     streams. It must never be changed within a
            %                     campaign.
            % The layout is a constant of this helper, so that a master seed
            % with a (phase, design) pair or a (phase, dataset, role) triple
            % determines a stream forever. campaignStreamIndex states the map.
            phases = {'pilot', 'scored', 'restart', 'development'};
            roles = PsyRATGamma1516Generator.streamRoles();
            positionsPerPhase = 100000;
            designNames = [{'S1', 'S2', 'S3'}, PsyRATGamma1516Generator.realisticCellNames(), {'reference_size'}];
            layout = struct('generator', 'mrg32k3a', 'phases', {phases}, 'datasetsPerPhase', positionsPerPhase, ...
                'designsPerPhase', positionsPerPhase, 'designNames', {designNames}, ...
                'roles', {roles}, 'numStreams', numel(phases) * positionsPerPhase * numel(roles));
        end

        function index = campaignStreamIndex(phase, position, role)
            % Index of a stream within the campaign's stream family:
            %
            %   index = ((phase number - 1) * 100,000 + (position - 1)) * 4 + role number
            %
            %   phase number   1 'pilot', 2 'scored', 3 'restart', 4 'development'
            %   role number    1 'design', 2 'hyperparameters', 3 'effects', 4 'data'
            %   position       for the role 'design': the DESIGN index within
            %                  the phase (1 to 100,000; campaignDesignIndex);
            %                  for the other three roles: the DATASET index
            %                  within the phase (1 to 100,000)
            %
            % So each phase owns 400,000 consecutive indices. Within a phase,
            % the indices 1, 5, 9, ... (role number 1) are the design streams
            % of designs 1, 2, 3, ..., and the indices 4k - 2, 4k - 1, and 4k
            % are the hyperparameter, effect, and data streams of dataset k.
            % A design stream is not tied to a dataset: design g and dataset
            % g share nothing but the block of four in which their indices
            % lie.
            %
            % The map is one to one from the designs (phase, design index)
            % and the dataset roles (phase, dataset, one of three roles) onto
            % 1 to 1,600,000: the role number is the index modulo 4, and the
            % phase and position follow from the quotient
            % (campaignStreamAddress is the inverse). Two designs, two
            % datasets, two phases, or two roles therefore never share a
            % stream, and no design stream is a dataset's stream.
            layout = PsyRATGamma1516Generator.campaignLayout();
            phaseNumber = find(strcmp(phase, layout.phases));
            assert(ischar(phase) && isscalar(phaseNumber), 'PsyRATGamma1516Generator:phase', ...
                'The phase must be one of: %s.', strjoin(layout.phases, ', '));
            roleNumber = find(strcmp(role, layout.roles));
            assert(ischar(role) && isscalar(roleNumber), 'PsyRATGamma1516Generator:role', ...
                'The stream role must be design, hyperparameters, effects, or data.');
            whole = isnumeric(position) && isscalar(position) && isfinite(position) && position == fix(position);
            if roleNumber == 1
                assert(whole && position >= 1 && position <= layout.designsPerPhase, 'PsyRATGamma1516Generator:designIndex', ...
                    'The design index must be an integer from 1 to %d.', layout.designsPerPhase);
            else
                assert(whole && position >= 1 && position <= layout.datasetsPerPhase, 'PsyRATGamma1516Generator:dataset', ...
                    'The dataset index must be an integer from 1 to %d.', layout.datasetsPerPhase);
            end
            index = ((phaseNumber - 1) * layout.datasetsPerPhase + (position - 1)) * numel(layout.roles) + roleNumber;
        end

        function address = campaignStreamAddress(index)
            % The inverse of campaignStreamIndex: the phase, the role, and
            % the position (design index for the role 'design', dataset index
            % otherwise) of a stream index of the campaign's family.
            layout = PsyRATGamma1516Generator.campaignLayout();
            assert(isnumeric(index) && isscalar(index) && isfinite(index) && index == fix(index) && ...
                index >= 1 && index <= layout.numStreams, 'PsyRATGamma1516Generator:stream', ...
                'A stream index of the campaign is an integer from 1 to %d.', layout.numStreams);
            nroles = numel(layout.roles);
            roleNumber = mod(index - 1, nroles) + 1;
            block = (index - roleNumber) / nroles;                       % (phase number - 1) * 100,000 + (position - 1)
            position = mod(block, layout.datasetsPerPhase) + 1;
            phaseNumber = (block - (position - 1)) / layout.datasetsPerPhase + 1;
            address = struct('phase', layout.phases{phaseNumber}, 'role', layout.roles{roleNumber}, 'position', position);
        end

        function index = campaignDesignIndex(design)
            % The design index of a design within a phase.
            %   design  a name of campaignLayout().designNames ('S1', 'S2',
            %           'S3', a cell of realisticCellNames, or
            %           'reference_size'): its position in that list, 1 to
            %           12; or an integer from 1 to 100,000, returned as it
            %           is (indices above 12 are assigned by the campaign's
            %           own table)
            layout = PsyRATGamma1516Generator.campaignLayout();
            if ischar(design)
                index = find(strcmp(design, layout.designNames));
                assert(isscalar(index), 'PsyRATGamma1516Generator:designIndex', ...
                    'Unknown design %s. The named designs are: %s.', design, strjoin(layout.designNames, ', '));
            else
                assert(isnumeric(design) && isscalar(design) && isfinite(design) && design == fix(design) && ...
                    design >= 1 && design <= layout.designsPerPhase, 'PsyRATGamma1516Generator:designIndex', ...
                    'The design index must be a design name or an integer from 1 to %d.', layout.designsPerPhase);
                index = design;
            end
        end

        function design = campaignDesign(masterSeed, phase, name, config)
            % The design of an arm or cell for the campaign: built from the
            % design stream that the master seed, the phase, and the design
            % index identify. Every dataset of the arm or cell in that phase
            % uses this design. The call is deterministic, so a design can be
            % built once and reused or built again for every dataset; the
            % results are identical.
            %
            %   masterSeed  integer from 0 to 2^32 - 1, one for the whole campaign
            %   phase       'pilot', 'scored', 'restart', or 'development'
            %   name        a named design ('S1', 'S2', 'S3', a cell of
            %               realisticCellNames, or 'reference_size'), built
            %               by its constructor with the default readings; or
            %               a design index above 12 together with CONFIG
            %   config      only with a design index: the configuration that
            %               build takes, without the field seed
            %
            % The design records its stream (design.stream): generator, seed
            % (the master seed), numStreams, streamIndex, and, set here and
            % only here, campaign (true), phase, designIndex, and designName.
            % simulateFromStreams accepts a design only with that record.
            localCheckSeed(masterSeed);
            layout = PsyRATGamma1516Generator.campaignLayout();
            designIndex = PsyRATGamma1516Generator.campaignDesignIndex(name);
            streamIndex = PsyRATGamma1516Generator.campaignStreamIndex(phase, designIndex, 'design');
            % A new stream object, at its start, used for this design alone.
            stream = RandStream.create(layout.generator, 'NumStreams', layout.numStreams, ...
                'StreamIndices', streamIndex, 'Seed', masterSeed);
            if ischar(name)
                % A named design is built by its constructor. The only thing
                % a caller may say about it is CONFIG.missingOccasions:
                % 'as_specified' (the default: the participants the
                % specification marks as missing an occasion miss it) or
                % 'complete' (they attend every occasion; see build). Any
                % other configuration is taken only with a design index
                % above the named ones.
                missing = 'as_specified';
                if nargin == 4
                    assert(isstruct(config) && isscalar(config) && isequal(fieldnames(config), {'missingOccasions'}), ...
                        'PsyRATGamma1516Generator:design', ...
                        ['A named design is built by its constructor; with a name the configuration may hold the field ' ...
                        'missingOccasions and nothing else. Any other configuration is taken only with a design index above %d.'], ...
                        numel(layout.designNames));
                    missing = config.missingOccasions;
                end
                % Validated HERE, before any constructor is called (review
                % 20261126-144350-370318522, finding 15): the constructors of
                % S1 and reference_size never receive the value, so a typo
                % would otherwise pass for those designs and fail for others.
                assert(ischar(missing) && any(strcmp(missing, {'as_specified', 'complete'})), ...
                    'PsyRATGamma1516Generator:design', 'missingOccasions must be ''as_specified'' or ''complete''.');
                switch name
                    case 'S1',             design = PsyRATGamma1516Generator.armS1(stream);
                    case 'S2',             design = PsyRATGamma1516Generator.armS2(stream, 'last', missing);
                    case 'S3',             design = PsyRATGamma1516Generator.armS3(stream, missing);
                    case 'reference_size', design = PsyRATGamma1516Generator.referenceSize(stream);
                    otherwise,             design = PsyRATGamma1516Generator.realisticCell(name, stream, 'last', missing);
                end
            else
                % Indices 1 to 12 always mean the named designs, so that an
                % index of the catalogue cannot stand for two designs.
                assert(designIndex > numel(layout.designNames), 'PsyRATGamma1516Generator:designIndex', ...
                    'Design indices 1 to %d belong to the named designs; ask for them by name.', numel(layout.designNames));
                assert(nargin == 4 && isstruct(config) && isscalar(config) && ~isfield(config, 'seed'), ...
                    'PsyRATGamma1516Generator:design', ...
                    'With a design index, give the configuration of build without the field seed.');
                config.seed = stream;
                design = PsyRATGamma1516Generator.build(config);
            end
            design.stream.campaign = true;
            design.stream.phase = phase;
            design.stream.designIndex = designIndex;
            design.stream.designName = design.name;
        end

        function streams = campaignStreams(masterSeed, phase, dataset)
            % The three streams of dataset number DATASET of a phase, all
            % from one master seed: hyperparameters, effects, and data. The
            % design is not a dataset's: it comes from campaignDesign and is
            % shared by the datasets of its arm or cell.
            %
            %   masterSeed  integer from 0 to 2^32 - 1, one for the whole campaign
            %   phase       'pilot', 'scored', 'restart', or 'development'
            %   dataset     1 to 100,000, unique within the phase (the campaign's
            %               table assigns the indices; no two datasets of a
            %               phase may be given the same one, whatever their
            %               arm or cell)
            %
            % Result: fields hyperparameters, effects, and data (the
            % RandStream objects, each at its start), and record, a plain
            % struct for the freeze record and the truth: generator, master
            % seed, number of streams, phase, dataset, and the three indices.
            %
            % Why one master seed: see the class header. In short, MATLAB
            % guarantees independence between streams that share a seed and a
            % number of streams and differ in their index, and gives no such
            % guarantee across seeds.
            %
            % The seeds that CmdStan's sampler uses are a separate matter and
            % are not produced here.
            localCheckSeed(masterSeed);
            layout = PsyRATGamma1516Generator.campaignLayout();
            streams = struct();
            index = struct();
            for k = 2:numel(layout.roles)                 % role 1, 'design', is not a dataset's
                role = layout.roles{k};
                index.(role) = PsyRATGamma1516Generator.campaignStreamIndex(phase, dataset, role);
                streams.(role) = RandStream.create(layout.generator, 'NumStreams', layout.numStreams, ...
                    'StreamIndices', index.(role), 'Seed', masterSeed);
            end
            streams.record = struct('generator', layout.generator, 'masterSeed', masterSeed, ...
                'numStreams', layout.numStreams, 'phase', phase, 'dataset', dataset, 'index', index);
        end

        %==================================================================
        % Designs of ruling R4 (every number from Draft 7; line cited)
        %==================================================================
        function design = armS1(designSeed)
            % Calibration arm S1 (Draft 7, line 342): 24 participants, two
            % occasions, complete; 50 and 50 trials per cell in the two
            % events; one moderator.
            %
            % In this and every other constructor, DESIGNSEED is either an
            % integer seed (the design stream is then makeStream('design',
            % seed)) or a RandStream object. A stream object is advanced by
            % the draws of the design, so build one design per stream
            % object; the design records which stream it came from
            % (design.stream). For the campaign, do not call the
            % constructors directly: campaignDesign creates the design
            % stream of the arm or cell and calls them.
            design = PsyRATGamma1516Generator.build(struct('name', 'S1', 'nsub', 24, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'fixed', 'value', [50 50]), 'nAbsent', 0, 'seed', designSeed));
        end

        function design = armS2(designSeed, absentOccasion, missingOccasions)
            % Calibration arm S2 (Draft 7, line 343): 24 participants, three
            % occasions, the last five participants miss one; 50 and 50
            % trials; two moderators and their product.
            %
            % The draft does not say WHICH occasion the five participants
            % miss. ABSENTOCCASION chooses: 'last' (default; each misses the
            % third occasion, the reading that matches arm S3, where the last
            % five miss the last occasion), 'cycle' (the first of the five
            % misses occasion 1, the next occasion 2, and so on), or an
            % occasion number. The default is reading 1 of the class header.
            % MISSINGOCCASIONS: 'as_specified' (default) or 'complete' (build).
            if nargin < 2, absentOccasion = 'last'; end
            if nargin < 3, missingOccasions = 'as_specified'; end
            design = PsyRATGamma1516Generator.build(struct('name', 'S2', 'nsub', 24, 'nocc', 3, 'nmod', 2, ...
                'counts', struct('rule', 'fixed', 'value', [50 50]), 'nAbsent', 5, ...
                'absentOccasion', absentOccasion, 'missingOccasions', missingOccasions, 'seed', designSeed));
        end

        function design = armS3(designSeed, missingOccasions)
            % Calibration arm S3 (Draft 7, line 344): 24 participants, two
            % occasions, the last five miss the second; trials per cell drawn
            % once with the design, 25 to 75 in one event and 100 to 200 in
            % the other; one moderator.
            %
            % Readings 3 and 4 of the class header apply: counts are uniform
            % on the integers of each interval, independently for every
            % participant-by-occasion cell (the cost calculation of the draft
            % uses the interval midpoints 50 and 150,
            % r4/operating_characteristics_10.py, line 117), and event 1 is
            % the event with 25 to 75 trials.
            % MISSINGOCCASIONS: 'as_specified' (default) or 'complete' (build).
            if nargin < 2, missingOccasions = 'as_specified'; end
            design = PsyRATGamma1516Generator.build(struct('name', 'S3', 'nsub', 24, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'uniform', 'value', [25 75; 100 200]), 'nAbsent', 5, ...
                'absentOccasion', 'last', 'missingOccasions', missingOccasions, 'seed', designSeed));
        end

        function names = realisticCellNames()
            % The eight cells of Draft 7, section 6 (table at lines 482 to
            % 491), in the order of the table.
            names = {'base', 'small', 'large', 'missing', 'two_moderators', 'balanced', 'three', 'three_missing'};
        end

        function design = realisticCell(name, designSeed, absentOccasion, missingOccasions)
            % One of the eight realistic cells (Draft 7, lines 482 to 491).
            %
            %   name            participants  occasions  trials (event 1 / 2)  feature
            %   base            80            2          reference counts
            %   small           40            2          reference counts
            %   large           120           2          reference counts
            %   missing         80            2          reference counts      20% miss occasion 2
            %   two_moderators  80            2          reference counts      two moderators and product
            %   balanced        80            2          50 / 50
            %   three           80            3          reference counts
            %   three_missing   60            3          50 / 100              20% miss one occasion
            %
            % Readings 1, 2, 3, and 6 of the class header apply: every cell
            % other than two_moderators has one moderator (the draft tests S4
            % on "the one-moderator set", line 420); the participants who
            % miss an occasion are the last 20% (16 of 80 and 12 of 60, the
            % numbers of r4/operating_characteristics_10.py, lines 123 and
            % 127); in three_missing the occasion missed is chosen by
            % ABSENTOCCASION as in armS2 (default 'last').
            % MISSINGOCCASIONS: 'as_specified' (default) or 'complete' (build).
            if nargin < 3, absentOccasion = 'last'; end
            if nargin < 4, missingOccasions = 'as_specified'; end
            reference = struct('rule', 'reference');
            config = struct('name', name, 'nmod', 1, 'nAbsent', 0, 'absentOccasion', 'last', ...
                'missingOccasions', missingOccasions, 'seed', designSeed);
            switch name
                case 'base',           config.nsub = 80;  config.nocc = 2; config.counts = reference;                          % line 484
                case 'small',          config.nsub = 40;  config.nocc = 2; config.counts = reference;                          % line 485
                case 'large',          config.nsub = 120; config.nocc = 2; config.counts = reference;                          % line 486
                case 'missing',        config.nsub = 80;  config.nocc = 2; config.counts = reference; config.nAbsent = 16;      % line 487: 20% of 80
                case 'two_moderators', config.nsub = 80;  config.nocc = 2; config.counts = reference; config.nmod = 2;          % line 488
                case 'balanced',       config.nsub = 80;  config.nocc = 2; config.counts = struct('rule', 'fixed', 'value', [50 50]);   % line 489
                case 'three',          config.nsub = 80;  config.nocc = 3; config.counts = reference;                          % line 490
                case 'three_missing',  config.nsub = 60;  config.nocc = 3; config.counts = struct('rule', 'fixed', 'value', [50 100]); % line 491
                    config.nAbsent = 12; config.absentOccasion = absentOccasion;                                               % line 491: 20% of 60
                otherwise
                    error('PsyRATGamma1516Generator:cell', 'Unknown realistic cell %s.', name);
            end
            design = PsyRATGamma1516Generator.build(config);
        end

        function design = referenceSize(designSeed)
            % The design of stage D1 (Draft 7, lines 548 to 549): 151
            % participants, two occasions, reference counts, about 118,000
            % scores. The draft does not state the number of moderators; one
            % is used here (reading 6 of the class header).
            design = PsyRATGamma1516Generator.build(struct('name', 'reference_size', 'nsub', 151, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'reference'), 'nAbsent', 0, 'seed', designSeed));
        end

        function points = referenceCountPercentiles()
            % The seven points of each event that the reference-count
            % quantile function passes through: the smallest value, the 10th,
            % 25th, 50th, 75th, and 90th percentiles, and the largest value
            % of the number of trials per participant in the reference
            % dataset (realdata_aggregates/aggregates.txt, line 10 for the
            % rarer event and line 5 for the other; Draft 7, lines 493 to
            % 498). Row 1 is event 1 of this generator.
            %
            % Reading 3 of the class header: event 1 is the rarer event
            % (median 49) and event 2 the other (median 341), the order in
            % which the draft names them. The draft does not assign event
            % numbers.
            points = struct( ...
                'probability', [0 0.10 0.25 0.50 0.75 0.90 1], ...
                'count', [6 21 31 49 71 88 133; ...              % aggregates.txt line 10 (fla_err)
                          155 266 306 341 368 384 404]);         % aggregates.txt line 5 (fla_cor)
        end

        function q = referenceCountQuantile(event, u)
            % Quantile function of the reference trial counts of one event:
            % straight lines through the seven points of
            % referenceCountPercentiles (Draft 7, lines 496 to 498).
            %   event  1 (rarer event) or 2
            %   u      probabilities in [0, 1], any array shape
            % The result is not rounded; build rounds after applying the
            % between-occasion factor.
            assert(isnumeric(event) && isscalar(event) && any(event == [1 2]), ...
                'PsyRATGamma1516Generator:event', 'The event must be 1 or 2.');
            assert(isnumeric(u) && isreal(u) && all(u(:) >= 0 & u(:) <= 1), ...
                'PsyRATGamma1516Generator:probability', 'Probabilities must lie in [0, 1].');
            points = PsyRATGamma1516Generator.referenceCountPercentiles();
            q = interp1(points.probability, points.count(event, :), u, 'linear');
        end

        function sd = referenceOccasionLogSd()
            % SD of the log of the factor by which a participant's trial
            % count varies between occasions in the reference-count designs:
            % 0.2 (Draft 7, lines 498 to 500, which call the number an
            % assumption because the reference data have one session).
            sd = 0.2;
        end

        %==================================================================
        % Design construction
        %==================================================================
        function design = build(config)
            % Build a design from a configuration struct. Fields of CONFIG:
            %   name     label
            %   nsub     participants
            %   nocc     occasions (2 or more)
            %   nmod     moderators, 1 or 2 (2 adds their product as a third term)
            %   counts   struct with field rule:
            %              'fixed'      value = [n1 n2], trials per cell by event
            %              'uniform'    value = [lo1 hi1; lo2 hi2], uniform integers,
            %                           drawn independently for every participant-
            %                           by-occasion cell
            %              'reference'  reference counts (see below)
            %              'explicit'   value = nsub x nocc x 2 array of counts; a
            %                           cell with zero counts in both events is
            %                           absent
            %   nAbsent  number of participants, the LAST ones, who miss one
            %            occasion (default 0; not used with explicit counts)
            %   absentOccasion  'last' (default), 'cycle', or an occasion number
            %   seed     design seed (an integer), or a RandStream object that
            %            serves as the design stream
            %
            % Moderators (Draft 7, lines 258 to 259 and 338): standard normal
            % draws, one per participant and moderator, drawn once per design
            % and standardized within the design to mean 0 and SD 1 (sample
            % SD, divisor n - 1, the convention of production's
            % psyrat_zscore_subjectlevel). With two moderators the third
            % term is the product of the two standardized moderators and is
            % not standardized again, as in production (line 7319 to 7320).
            %
            % Reference counts (Draft 7, lines 493 to 500). Each participant
            % and event gets a base count Q(u), u uniform, from
            % referenceCountQuantile. The count of an occasion is the base
            % count times exp(0.2 * z), z standard normal, rounded to the
            % nearest integer, and at least 1. Reading 5 of the class header
            % applies: u is independent between the two events; z is
            % independent between occasions and events; the factor has median
            % 1 (not mean 1); rounding is to the nearest integer after the
            % factor is applied.
            %
            % The design stream is consumed in a fixed order: moderators,
            % then counts. Counts are drawn for every cell, absent ones
            % included, so that the pattern of absences does not shift the
            % draws of the other cells.
            id = 'PsyRATGamma1516Generator:design';
            for f = {'name', 'nsub', 'nocc', 'nmod', 'counts', 'seed'}
                assert(isfield(config, f{1}), id, 'The design configuration lacks the field %s.', f{1});
            end
            nsub = config.nsub; nocc = config.nocc; nmod = config.nmod;
            whole = @(v) isnumeric(v) && isscalar(v) && isfinite(v) && v == fix(v);
            assert(whole(nsub) && nsub >= 2 && whole(nocc) && nocc >= 2, id, ...
                'At least two participants and two occasions are required.');
            assert(whole(nmod) && any(nmod == [1 2]), id, 'The number of moderators must be 1 or 2.');
            nAbsent = 0;
            if isfield(config, 'nAbsent'), nAbsent = config.nAbsent; end
            absentOccasion = 'last';
            if isfield(config, 'absentOccasion'), absentOccasion = config.absentOccasion; end
            assert(whole(nAbsent) && nAbsent >= 0 && nAbsent < nsub, id, ...
                'The number of participants who miss an occasion must be an integer below the number of participants.');
            % config.missingOccasions, 'as_specified' (default) or 'complete'.
            % 'complete' builds the SAME design with nobody missing an
            % occasion: the moderators and the counts of every cell are the
            % draws of the same stream in the same order (counts are drawn
            % for every cell, absent ones included, see above), so the cells
            % that exist under 'as_specified' are unchanged and the cells
            % that were absent get the counts the stream drew for them. It
            % exists because production's loader does not load a table in
            % which participants differ in their number of event-by-occasion
            % cells (psyrat_loadfile.m, meas:mismatchedoccasions); which of
            % the two is the campaign's design is the owner's ruling, not
            % this helper's. A design built 'complete' that would otherwise
            % have absences says so (fields missingOccasions and
            % nAbsentAsSpecified); a design without absences is the same
            % struct under both values.
            missingOccasions = 'as_specified';
            if isfield(config, 'missingOccasions'), missingOccasions = config.missingOccasions; end
            assert(ischar(missingOccasions) && any(strcmp(missingOccasions, {'as_specified', 'complete'})), id, ...
                'missingOccasions must be ''as_specified'' or ''complete''.');
            nAbsentAsSpecified = nAbsent;
            if strcmp(missingOccasions, 'complete')
                nAbsent = 0;
            end
            if isa(config.seed, 'RandStream')
                assert(isscalar(config.seed), id, 'The design stream must be one RandStream object.');
                stream = config.seed;
            else
                stream = PsyRATGamma1516Generator.makeStream('design', config.seed);
            end
            % What identifies the stream, recorded before any number is drawn.
            % The record holds identifiers only (text and whole numbers),
            % never the stream object or its state. The last four fields say
            % whether the design is a design of the campaign; only
            % campaignDesign sets them, because only there is the stream
            % known to be a new design stream at its start. For any other
            % design the design index is 0, which is not a design index of
            % the campaign (those start at 1). It must not be NaN: NaN is
            % not equal to NaN, so a NaN here would make two identical
            % designs, and every truth that holds them, compare as unequal
            % under isequal.
            streamRecord = struct('generator', stream.Type, 'seed', double(stream.Seed), ...
                'numStreams', double(stream.NumStreams), 'streamIndex', double(stream.StreamIndex), ...
                'campaign', false, 'phase', '', 'designIndex', 0, 'designName', '');

            % ---- moderators -------------------------------------------------
            z = randn(stream, nsub, nmod);
            z = (z - mean(z, 1)) ./ std(z, 0, 1);
            terms = z;
            if nmod == 2, terms = [z, z(:, 1) .* z(:, 2)]; end

            % ---- trial counts -----------------------------------------------
            assert(isstruct(config.counts) && isfield(config.counts, 'rule'), id, 'counts must be a struct with the field rule.');
            counts = zeros(nsub, nocc, 2);
            switch config.counts.rule
                case 'fixed'
                    value = config.counts.value;
                    assert(isnumeric(value) && numel(value) == 2, id, 'A fixed count rule needs two counts.');
                    counts(:, :, 1) = value(1);
                    counts(:, :, 2) = value(2);
                    countText = sprintf('%d and %d trials per cell in events 1 and 2', value(1), value(2));
                case 'uniform'
                    value = config.counts.value;
                    assert(isnumeric(value) && isequal(size(value), [2 2]) && all(value(:, 1) <= value(:, 2)), id, ...
                        'A uniform count rule needs [lo1 hi1; lo2 hi2].');
                    for e = 1:2
                        counts(:, :, e) = randi(stream, value(e, :), nsub, nocc);
                    end
                    countText = sprintf('uniform integers %d to %d (event 1) and %d to %d (event 2), per cell', ...
                        value(1, 1), value(1, 2), value(2, 1), value(2, 2));
                case 'reference'
                    u = rand(stream, nsub, 2);                         % one base probability per participant and event
                    occasionFactor = exp(PsyRATGamma1516Generator.referenceOccasionLogSd() * randn(stream, [nsub nocc 2]));
                    for e = 1:2
                        base = PsyRATGamma1516Generator.referenceCountQuantile(e, u(:, e));   % nsub x 1
                        counts(:, :, e) = max(1, round(base .* occasionFactor(:, :, e)));
                    end
                    countText = 'reference counts: quantile function of the reference dataset times a lognormal occasion factor (log SD 0.2)';
                case 'explicit'
                    counts = config.counts.value;
                    assert(isnumeric(counts) && isequal(size(counts), [nsub nocc 2]), id, ...
                        'Explicit counts must be participants by occasions by 2.');
                    countText = 'explicit counts';
                otherwise
                    error(id, 'Unknown count rule %s.', config.counts.rule);
            end

            % ---- absent participant-by-occasion cells -------------------------
            present = true(nsub, nocc);
            if strcmp(config.counts.rule, 'explicit')
                % Explicit counts state the absences themselves: a cell
                % without trials in either event is absent. (A cell with
                % trials in one event only is refused by validateDesign.)
                % The nAbsent the CALLER gave is checked, not the value
                % 'complete' reset to 0 above (review
                % 20261126-144350-370318522, finding 13).
                assert(nAbsentAsSpecified == 0, id, 'With explicit counts, mark an absent cell by zero counts and leave nAbsent at 0.');
                present = any(counts > 0, 3);
                % 'complete' promises that every participant attends every
                % occasion. Explicit counts carry no counts for a cell they
                % leave empty, so there is nothing to fill it with: refused
                % rather than returned with the cell still absent.
                assert(~(strcmp(missingOccasions, 'complete') && ~all(present(:))), id, ...
                    ['missingOccasions ''complete'' with explicit counts that leave %d participant-by-occasion ' ...
                    'cell(s) empty: explicit counts must give every cell a count under ''complete''.'], nnz(~present));
            end
            for k = 1:nAbsent
                p = nsub - nAbsent + k;                % the last nAbsent participants, in order
                if ischar(absentOccasion) && strcmp(absentOccasion, 'last')
                    o = nocc;
                elseif ischar(absentOccasion) && strcmp(absentOccasion, 'cycle')
                    o = mod(k - 1, nocc) + 1;
                else
                    assert(whole(absentOccasion) && absentOccasion >= 1 && absentOccasion <= nocc, id, ...
                        'absentOccasion must be ''last'', ''cycle'', or an occasion number.');
                    o = absentOccasion;
                end
                present(p, o) = false;
            end
            % An absent cell has no rows in either event.
            counts(repmat(~present, [1 1 2])) = 0;

            nterm = size(terms, 2);
            design = struct('name', config.name, 'nsub', nsub, 'nocc', nocc, 'nmod', nmod, 'nterm', nterm, ...
                'kdim', 2 * nterm, 'z', z, 'terms', terms, 'counts', counts, 'present', present, ...
                'ntrl', max(counts(:)), 'nobs', sum(counts(:)), 'seed', streamRecord.seed, ...
                'stream', streamRecord, 'countRule', countText);
            if strcmp(missingOccasions, 'complete') && nAbsentAsSpecified > 0
                design.missingOccasions = 'complete';
                design.nAbsentAsSpecified = nAbsentAsSpecified;
            end
            PsyRATGamma1516Generator.validateDesign(design);
        end

        function validateDesign(design)
            % Refuse a design that the model or production's input rules do
            % not admit, before anything is simulated.
            id = 'PsyRATGamma1516Generator:design';
            for f = {'nsub', 'nocc', 'nmod', 'nterm', 'kdim', 'z', 'terms', 'counts', 'present', 'ntrl', 'nobs'}
                assert(isfield(design, f{1}), id, 'The design lacks the field %s.', f{1});
            end
            nsub = design.nsub; nocc = design.nocc;
            assert(isequal(size(design.counts), [nsub nocc 2]) && isequal(size(design.present), [nsub nocc]) && ...
                islogical(design.present), id, 'counts must be participants by occasions by 2 and present a logical mask.');
            counts = design.counts;
            assert(all(isfinite(counts(:)) & counts(:) >= 0 & counts(:) == fix(counts(:))), id, ...
                'Trial counts must be nonnegative integers.');
            % Both events must be observed in exactly the cells marked present
            % (production requires both events at the same occasions for
            % every participant: local_gamma_difftrt_shared_occasions).
            assert(isequal(counts(:, :, 1) > 0, design.present) && isequal(counts(:, :, 2) > 0, design.present), id, ...
                'Every present cell needs at least one trial in both events, and an absent cell none.');
            assert(all(any(design.present, 2)) && all(any(design.present, 1)), id, ...
                'Every participant must attend an occasion and every occasion must have a participant.');
            % Production numbers the occasions in the order in which they
            % first appear after sorting by participant. The first
            % participant must attend every occasion for that order to be the
            % generator's (see the class header on index sharing).
            assert(all(design.present(1, :)), id, ...
                'The first participant must attend every occasion, so that production numbers the occasions as the generator does.');
            assert(any(design.nmod == [1 2]) && isequal(size(design.z), [nsub design.nmod]) && ...
                design.nterm == 1 + 2 * (design.nmod == 2) && isequal(size(design.terms), [nsub design.nterm]) && ...
                design.kdim == 2 * design.nterm, id, 'Moderator fields are inconsistent.');
            assert(all(isfinite(design.z(:))), id, 'Moderator values must be finite.');
            % The program needs at least as many participants as person-design
            % columns (line 266) and at least two trial levels (line 157).
            assert(nsub >= 1 + design.nterm, id, 'The design has fewer participants than person-design columns.');
            assert(design.ntrl == max(counts(:)) && design.ntrl >= 2, id, 'At least two trial levels are required.');
            assert(design.nobs == sum(counts(:)), id, 'nobs must equal the sum of the cell counts.');
        end

        function index = rowIndex(design)
            % Participant, occasion, event, and trial index of every row, in
            % the row order of the generated table: participants in order,
            % within a participant the occasions attended, within an occasion
            % event 1 then event 2, within a cell trials 1 to n. This is the
            % order production sorts into (psyrat_computevarcomp.m, line 7232).
            n = design.nobs;
            index = struct('p', zeros(n, 1), 'o', zeros(n, 1), 'e', zeros(n, 1), 't', zeros(n, 1));
            row = 0;
            for p = 1:design.nsub
                for o = 1:design.nocc
                    if ~design.present(p, o), continue; end
                    for e = 1:2
                        count = design.counts(p, o, e);
                        rows = row + (1:count)';
                        index.p(rows) = p;
                        index.o(rows) = o;
                        index.e(rows) = e;
                        index.t(rows) = (1:count)';
                        row = row + count;
                    end
                end
            end
            assert(row == n, 'PsyRATGamma1516Generator:design', 'The row index does not cover the design.');
        end

        %==================================================================
        % Simulation
        %==================================================================
        function [data, truth, loglik] = simulate(design, spec, parameterSeed, dataSeed, options)
            % One dataset with its hyperparameters drawn from the joint prior
            % SPEC (a configuration of PsyRATGamma1516Prior), determined by
            % the design (which carries its design seed), the parameter seed,
            % and the data seed. For tests and small-scale use; the campaign
            % uses simulateFromStreams with a design of campaignDesign and
            % the streams of campaignStreams.
            if nargin < 5, options = struct(); end
            hyper = PsyRATGamma1516Prior.draw(spec, ...
                PsyRATGamma1516Generator.makeStream('hyperparameters', parameterSeed), design.nmod);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(design, hyper, ...
                PsyRATGamma1516Generator.makeStream('effects', parameterSeed), ...
                PsyRATGamma1516Generator.makeStream('data', dataSeed), options);
            truth.seeds = struct('design', design.seed, 'parameters', parameterSeed, 'data', dataSeed);
        end

        function [data, truth, loglik] = campaignDataset(masterSeed, phase, design, dataset, spec, options)
            % One dataset of the campaign from identifiers alone: the master
            % seed, the phase, the design (a name of the catalogue, or a
            % design that campaignDesign returned), the dataset index, and
            % the prior configuration. Every stream is created here, new and
            % at its start, so the result does not depend on any earlier
            % call, and calling it twice gives the same dataset twice.
            %
            % This is the entry point to prefer in the campaign. It is the
            % sequence campaignDesign, campaignStreams, simulateFromStreams.
            if nargin < 6, options = struct(); end
            if ischar(design)
                design = PsyRATGamma1516Generator.campaignDesign(masterSeed, phase, design);
            end
            streams = PsyRATGamma1516Generator.campaignStreams(masterSeed, phase, dataset);
            [data, truth, loglik] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, streams, options);
        end

        function [data, truth, loglik] = simulateFromStreams(design, spec, streams, options)
            % One dataset of the campaign: hyperparameters from the joint
            % prior SPEC, effects, and scores, each from its own stream of
            % STREAMS (the result of campaignStreams for this dataset), on
            % the DESIGN of the dataset's arm or cell (the result of
            % campaignDesign). Many datasets use one design.
            %
            % A design is refused unless it is a design of the same campaign
            % and phase as the dataset: built by campaignDesign, with the
            % same generator, master seed, and number of streams, in the same
            % phase. Which arm or cell a dataset belongs to is the business
            % of the campaign's table and is not checked here; the truth
            % records the design that was used.
            %
            % The streams are refused unless they are the three streams that
            % their record names and each is at its start (see below). The
            % design is a plain struct of numbers and is not consumed; the
            % stream objects are, so every call needs a new set from
            % campaignStreams. campaignDataset does all of this in one call.
            %
            % truth.streams is the record of campaignStreams with the design
            % added: designIndex, designName, and index.design (the stream
            % index of the design stream) beside the three indices of the
            % dataset. truth.designStream is the full record of the design.
            if nargin < 4, options = struct(); end
            id = 'PsyRATGamma1516Generator:stream';
            assert(isstruct(streams) && all(isfield(streams, {'hyperparameters', 'effects', 'data', 'record'})), ...
                id, 'The streams must come from campaignStreams.');
            record = streams.record;
            assert(isstruct(record) && isscalar(record) && ...
                all(isfield(record, {'generator', 'masterSeed', 'numStreams', 'phase', 'dataset', 'index'})), ...
                id, 'The record of the streams is incomplete. The streams must come from campaignStreams.');
            assert(isstruct(design) && isfield(design, 'stream') && isstruct(design.stream) && ...
                all(isfield(design.stream, {'generator', 'seed', 'numStreams', 'streamIndex', 'campaign', 'phase', 'designIndex', 'designName'})) && ...
                isequal(design.stream.campaign, true), id, ...
                'The design is not a design of the campaign. Build it with campaignDesign.');
            from = design.stream;
            assert(strcmp(from.generator, record.generator) && from.seed == record.masterSeed && ...
                from.numStreams == record.numStreams, id, ...
                'The design belongs to another stream family (generator, master seed, or number of streams) than the dataset.');
            assert(strcmp(from.phase, record.phase), id, ...
                'The design belongs to the phase %s and the dataset to the phase %s.', from.phase, record.phase);
            % The record must be the one campaignDesign wrote: its stream
            % index is the design stream of its phase and design index.
            address = PsyRATGamma1516Generator.campaignStreamAddress(from.streamIndex);
            assert(strcmp(address.role, 'design') && strcmp(address.phase, from.phase) && ...
                isequal(address.position, from.designIndex), id, ...
                'The stream record of the design is not consistent with its phase and design index.');
            % The three streams must be the streams that the record names,
            % each at its start. A RandStream object is advanced by every
            % draw, so a set of streams that an earlier call has used would
            % give other numbers under the same record. Such a set is
            % refused: the dataset is then a function of the identifiers in
            % the record (generator, master seed, number of streams, phase,
            % dataset) and of nothing that another call left behind. "At its
            % start" is checked by comparing the state of each stream with
            % the state of a stream created here from the same identifiers.
            roles = {'hyperparameters', 'effects', 'data'};
            for k = 1:numel(roles)
                role = roles{k};
                stream = streams.(role);
                named = PsyRATGamma1516Generator.campaignStreamIndex(record.phase, record.dataset, role);
                assert(isa(stream, 'RandStream') && isscalar(stream) && isequal(record.index.(role), named) && ...
                    strcmp(stream.Type, record.generator) && double(stream.Seed) == record.masterSeed && ...
                    double(stream.NumStreams) == record.numStreams && double(stream.StreamIndex) == named, id, ...
                    'The %s stream is not the stream that the record names for dataset %d of the phase %s.', ...
                    role, record.dataset, record.phase);
                fresh = RandStream.create(record.generator, 'NumStreams', record.numStreams, ...
                    'StreamIndices', named, 'Seed', record.masterSeed);
                assert(isequal(stream.State, fresh.State), id, ...
                    ['The %s stream has already been used. Streams are consumed by a call; ' ...
                    'get a new set from campaignStreams for every dataset, or call campaignDataset.'], role);
            end
            hyper = PsyRATGamma1516Prior.draw(spec, streams.hyperparameters, design.nmod);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(design, hyper, ...
                streams.effects, streams.data, options);
            record.designIndex = from.designIndex;
            record.designName = from.designName;
            record.index.design = from.streamIndex;
            truth.streams = record;
        end

        function [data, truth, loglik] = generate(design, hyper, effectsStream, dataStream, options)
            % Draw every random effect, then the scores, for one design and
            % one hyperparameter set.
            %
            %   design         from build or a named constructor
            %   hyper          one hyperparameter set (PsyRATGamma1516Prior.draw,
            %                  pick, or medianSet): b, b_sigma, b_dim,
            %                  b_sigma_dim, sd_<block>, cor_<block>
            %   effectsStream  RandStream for the random effects
            %   dataStream     RandStream for the scores
            %   options.family 'gamma' (default) or 'lognormal'. The lognormal
            %                  option is for the misfit experiment (stage P6,
            %                  Draft 7, lines 542 to 544): scores are lognormal
            %                  with the same conditional mean mu and SD sigma
            %                  as the Gamma model, that is, with
            %                  log-variance s2 = log(1 + (sigma / mu)^2) and
            %                  log-mean log(mu) - s2 / 2.
            %
            % Outputs
            %   data    table in the toolbox's input contract, one row per
            %           single-trial score: id ('P001', ...), meas, event
            %           ('E1', 'E2'), time ('O01', ...), dim1 and, with two
            %           moderators, dim2. The meas column holds the scores as
            %           CmdStan will receive them (seven significant digits).
            %   truth   hyper, effects (person nsub x 4; occasion nocc x 2;
            %           trial ntrl x 2; personOccasion nsub x nocc x 2;
            %           personTrial nsub x ntrl x 2; trialOccasion
            %           ntrl x nocc x 2), fixedLogMean and fixedLogSigma
            %           (nsub x 2), index (p, o, e, t per row), rowLogMean and
            %           rowLogSigma, unrounded (scores before rounding),
            %           family, refused, refusalReason, design, and
            %             designStream the record of the stream the design
            %                          was drawn from (design.stream; an
            %                          empty struct for a design typed by
            %                          hand without one)
            %             summary      per-dataset summaries for reporting
            %                          extreme draws (see below)
            %             environment  MATLAB release, version, and platform
            %             tableSha256  hash of the table (tableHash)
            %           Effects are drawn on full grids, so levels that no row
            %           uses (an absent cell, a trial level beyond a cell's
            %           count) have values too; they are draws from the prior
            %           that the data do not inform.
            %   loglik  total and event (1 x 2): the joint Gamma log
            %           likelihood of the transmitted scores at the generating
            %           values, all constants included, as program line 490
            %           defines it. With the lognormal option it is still the
            %           GAMMA log density, because that is the quantity the
            %           program reports. NaN if the dataset is refused.
            %
            % Refusal (Draft 7, lines 383 to 384; class header): a dataset
            % with a transmitted score that is not finite, not positive, or
            % positive but below realmin is marked refused, from the scores
            % alone (refusalOfScores), and is returned so that the campaign
            % can count it.
            %
            % truth.summary
            %   nRows               number of scores
            %   smallestScore, largestScore   over the transmitted scores that
            %                       are numbers (NaN if none is)
            %   anyZeroScore        a transmitted score is exactly zero (a
            %                       Gamma draw with a very small shape can
            %                       underflow)
            %   anyNonFiniteScore   a transmitted score is NaN or infinite
            %   nRefusedRows        rows whose score is not finite, not
            %                       positive, or positive and below realmin
            %                       (0 unless the dataset is refused)
            %   nRefusedRowsByEvent the same by event (1 x 2)
            %   shapeRange          smallest and largest Gamma shape over rows
            %   shapeRangeByEvent   the same by event (2 x 2; one row per event)
            %   nRowsWithoutGammaParameters   rows whose shape or rate is not a
            %                       finite positive number
            %   anyBelowSmallestNormalScore   a transmitted score is positive
            %                       and below realmin (2.2250738585072014e-308),
            %                       which CmdStan cannot read; the dataset is
            %                       then refused
            %   nBelowSmallestNormalRows      the number of such rows (they are
            %                       also counted in nRefusedRows)
            % The last two fields follow the others so that the order of the
            % fields that existed before them is unchanged.
            if nargin < 5, options = struct(); end
            family = 'gamma';
            if isfield(options, 'family'), family = options.family; end
            assert(ischar(family) && any(strcmp(family, {'gamma', 'lognormal'})), ...
                'PsyRATGamma1516Generator:family', 'The score family must be ''gamma'' or ''lognormal''.');
            assert(isa(effectsStream, 'RandStream') && isa(dataStream, 'RandStream'), ...
                'PsyRATGamma1516Generator:stream', 'Two RandStream objects are required. The global stream is never used.');
            PsyRATGamma1516Generator.validateDesign(design);
            localValidateHyper(hyper, design);

            % ---- 1. random effects (parameter side) ------------------------
            effects = PsyRATGamma1516Generator.drawEffects(design, hyper, effectsStream);

            % ---- 2. row quantities: log mean, log SD, Gamma shape and rate ---
            rows = PsyRATGamma1516Generator.rowQuantities(design, hyper, effects);
            index = rows.index;
            n = numel(rows.logMean);
            % A row whose Gamma parameters are not finite positive numbers has
            % no distribution to draw from. Its score is defined as NaN, which
            % the refusal rule below then finds in the data.
            usable = isfinite(rows.shape) & rows.shape > 0 & isfinite(rows.rate) & rows.rate > 0;

            % ---- 3. scores (data side) --------------------------------------
            raw = NaN(n, 1);
            switch family
                case 'gamma'
                    % A Gamma(shape, rate) variate is a Gamma(shape, 1) variate divided by the rate.
                    raw(usable) = PsyRATGamma1516Prior.gammaUnit(dataStream, rows.shape(usable)) ./ rows.rate(usable);
                case 'lognormal'
                    % shape = (mu / sigma)^2, so the log-variance log(1 + (sigma / mu)^2) is log(1 + 1 / shape).
                    logVariance = log1p(1 ./ rows.shape(usable));
                    raw(usable) = exp(rows.logMean(usable) - logVariance / 2 + sqrt(logVariance) .* randn(dataStream, nnz(usable), 1));
            end

            % ---- 4. scores as CmdStan receives them, and the refusal rule ----
            meas = PsyRATGamma1516Generator.asTransmitted(raw);
            % Decided from the transmitted scores alone (refusalOfScores);
            % no random number is used, so the draws above are unaffected.
            [refusedRows, reason, belowNormalRows] = PsyRATGamma1516Generator.refusalOfScores(meas);
            refused = any(refusedRows);
            if refused
                if ~all(usable)
                    reason = [reason ' (the Gamma shape or rate of a row is not a finite positive number, so its score is NaN)'];
                end
            end

            % ---- 5. joint log likelihood at the generating values -----------
            loglik = struct('total', NaN, 'event', [NaN NaN], ...
                'definition', 'sum of gamma_lpdf(transmitted score | shape, rate) at the generating values');
            if ~refused
                rowLogDensity = localRowLogDensity(meas, rows.shape, rows.rate);
                loglik.total = sum(rowLogDensity);
                loglik.event = [sum(rowLogDensity(index.e == 1)), sum(rowLogDensity(index.e == 2))];
            end

            % ---- 6. table in the input contract ------------------------------
            idLabels = arrayfun(@(k) sprintf('P%03d', k), (1:design.nsub)', 'UniformOutput', false);
            timeLabels = arrayfun(@(k) sprintf('O%02d', k), (1:design.nocc)', 'UniformOutput', false);
            eventLabels = {'E1'; 'E2'};
            id = idLabels(index.p);
            event = eventLabels(index.e);
            time = timeLabels(index.o);
            dim1 = design.z(index.p, 1);
            data = table(id, meas, event, time, dim1);
            if design.nmod == 2, data.dim2 = design.z(index.p, 2); end

            % ---- 7. summaries for reporting extreme draws --------------------
            first = index.e == 1; second = index.e == 2;
            summary = struct('nRows', n, ...
                'smallestScore', min(meas, [], 'omitnan'), 'largestScore', max(meas, [], 'omitnan'), ...
                'anyZeroScore', any(meas == 0), 'anyNonFiniteScore', any(~isfinite(meas)), ...
                'nRefusedRows', nnz(refusedRows), ...
                'nRefusedRowsByEvent', [nnz(refusedRows & first), nnz(refusedRows & second)], ...
                'shapeRange', [min(rows.shape), max(rows.shape)], ...
                'shapeRangeByEvent', [min(rows.shape(first)), max(rows.shape(first)); min(rows.shape(second)), max(rows.shape(second))], ...
                'nRowsWithoutGammaParameters', nnz(~usable), ...
                'anyBelowSmallestNormalScore', any(belowNormalRows), ...
                'nBelowSmallestNormalRows', nnz(belowNormalRows));
            environment = struct('matlabRelease', version('-release'), 'matlabVersion', version, 'computer', computer('arch'));
            % The stream the design came from, kept at the top level of the
            % truth so that a dataset names its design without a search.
            designStream = struct();
            if isfield(design, 'stream'), designStream = design.stream; end

            truth = struct('hyper', hyper, 'effects', effects, 'fixedLogMean', rows.fixed(:, 1:2), ...
                'fixedLogSigma', rows.fixed(:, 3:4), 'index', index, 'rowLogMean', rows.logMean, 'rowLogSigma', rows.logSigma, ...
                'unrounded', raw, 'family', family, 'refused', refused, 'refusalReason', reason, 'design', design, ...
                'designStream', designStream, 'summary', summary, 'environment', environment, 'tableSha256', PsyRATGamma1516Generator.tableHash(data));
        end

        function rows = rowQuantities(design, hyper, effects)
            % The log mean, log residual SD, Gamma shape, and Gamma rate of
            % every row, from the coefficients, the moderators, and GIVEN
            % effects. No random number is used. generate calls this method
            % with the effects it drew; a test calls it with effects typed by
            % hand, to compare the result with values worked out from the
            % statements of the Stan program.
            %
            % Fields: index (p, o, e, t per row), logMean, logSigma, shape
            % ((mu / sigma)^2), rate (mu / sigma^2), and fixed (participants
            % by 4: the part that the coefficients and moderators determine).
            PsyRATGamma1516Generator.validateDesign(design);
            localValidateHyper(hyper, design);
            localValidateEffects(effects, design);
            index = PsyRATGamma1516Generator.rowIndex(design);
            [logMean, logSigma, fixed] = localPredictor(design, hyper, effects, index);
            mu = exp(logMean);
            sigma = exp(logSigma);
            rows = struct('index', index, 'logMean', logMean, 'logSigma', logSigma, ...
                'shape', (mu ./ sigma) .^ 2, ...     % Gamma shape, nu / 2 in the program
                'rate', mu ./ sigma .^ 2, ...        % Gamma rate, (nu / 2) / mu in the program
                'fixed', fixed);
        end

        function [rows, loglik] = evaluate(design, hyper, effects, meas)
            % Row quantities and the joint Gamma log likelihood for GIVEN
            % effects and GIVEN scores (one score per row, in the row order of
            % rowIndex). No random number is used. This is the code path of
            % generate with the two random steps replaced by the caller's
            % values; rows gains the field logDensity.
            rows = PsyRATGamma1516Generator.rowQuantities(design, hyper, effects);
            assert(isnumeric(meas) && isreal(meas) && numel(meas) == numel(rows.logMean), ...
                'PsyRATGamma1516Generator:scores', 'One score per row of the design is required (%d rows).', numel(rows.logMean));
            rows.logDensity = localRowLogDensity(double(meas(:)), rows.shape, rows.rate);
            loglik = struct('total', sum(rows.logDensity), ...
                'event', [sum(rows.logDensity(rows.index.e == 1)), sum(rows.logDensity(rows.index.e == 2))], ...
                'definition', 'sum of gamma_lpdf(score | shape, rate) at the given values');
        end

        function hash = tableHash(data)
            % SHA-256 of a generated table, as lower-case hexadecimal text, so
            % that determinism can be audited across MATLAB releases and a
            % fitted table can be identified without storing it twice.
            %
            % What is hashed, column by column in the order of the table: the
            % column name followed by a line feed; then, for a text column,
            % its values joined by line feeds and followed by one line feed,
            % and for a numeric column the 8 bytes of every value as an
            % IEEE 754 double in the byte order of the machine (little-endian
            % on every platform MATLAB supports). The hash therefore changes
            % if any score changes in its last bit.
            %
            % The hash uses the Java runtime. If MATLAB was started without
            % it, the result says so and is not a hash.
            assert(istable(data), 'PsyRATGamma1516Generator:table', 'A table is required.');
            if ~usejava('jvm')
                hash = 'unavailable: MATLAB is running without Java';
                return;
            end
            names = data.Properties.VariableNames;
            parts = cell(2 * numel(names), 1);
            for k = 1:numel(names)
                column = data.(names{k});
                parts{2 * k - 1} = [reshape(uint8(names{k}), [], 1); uint8(10)];
                if iscellstr(column) %#ok<ISCLSTR>
                    parts{2 * k} = [reshape(uint8(strjoin(reshape(column, 1, []), char(10))), [], 1); uint8(10)];
                elseif isnumeric(column) && isreal(column)
                    parts{2 * k} = reshape(typecast(double(column(:)), 'uint8'), [], 1);
                else
                    error('PsyRATGamma1516Generator:table', 'Column %s is neither text nor real numbers.', names{k});
                end
            end
            bytes = vertcat(parts{:});
            digest = java.security.MessageDigest.getInstance('SHA-256');
            digest.update(typecast(bytes, 'int8'));
            hash = lower(sprintf('%02x', typecast(digest.digest(), 'uint8')));
        end

        function effects = drawEffects(design, hyper, stream)
            % Every random effect of the model, drawn from its prior given
            % the hyperparameters. Each block is multivariate normal with
            % covariance diag(sd) * correlation * diag(sd), independently for
            % every level. The stream is consumed block by block in this
            % order: person, occasion, trial, person-by-occasion,
            % person-by-trial, trial-by-occasion.
            %
            % A row vector z of independent standard normals times F', where
            % F = diag(sd) * chol(correlation, 'lower'), has covariance F * F'.
            nsub = design.nsub; nocc = design.nocc; ntrl = design.ntrl;
            effects = struct();
            effects.person = randn(stream, nsub, 4) * localFactor(hyper.sd_id, hyper.cor_id)';
            effects.occasion = randn(stream, nocc, 2) * localFactor(hyper.sd_occ, hyper.cor_occ)';
            effects.trial = randn(stream, ntrl, 2) * localFactor(hyper.sd_trl, hyper.cor_trl)';
            % Interaction grids: level (row, column) is stored at linear
            % position (column - 1) * rows + row, then reshaped.
            effects.personOccasion = reshape(randn(stream, nsub * nocc, 2) * localFactor(hyper.sd_oid, hyper.cor_oid)', nsub, nocc, 2);
            effects.personTrial = reshape(randn(stream, nsub * ntrl, 2) * localFactor(hyper.sd_tid, hyper.cor_tid)', nsub, ntrl, 2);
            effects.trialOccasion = reshape(randn(stream, ntrl * nocc, 2) * localFactor(hyper.sd_to, hyper.cor_to)', ntrl, nocc, 2);
        end

        function out = asTransmitted(y)
            % The values that CmdStan receives for the scores Y: each value
            % printed as the bundled data writer prints it and read back.
            %
            % The writer's rule (bundled_dependents/MatlabStan-2.15.1.0/
            % +mstan/rdump.m, lines 20 to 27): a vector is printed with '%d',
            % unless one of its elements exceeds the largest 32-bit integer,
            % in which case the whole vector is printed with '%f' (six
            % decimals). Under '%d' MATLAB prints an integer-valued double as
            % an integer and any other double in '%e' form, mantissa with six
            % decimals: seven significant digits. Both branches are applied
            % here. The result is a column vector.
            y = double(y(:));
            if any(y > double(intmax('int32')))
                text = sprintf('%f,', y);
            else
                text = sprintf('%d,', y);
            end
            out = sscanf(text, '%f,');
            assert(numel(out) == numel(y), 'PsyRATGamma1516Generator:transmit', ...
                'Reading back the printed scores changed their number.');
        end

        function [refusedRows, reason, belowNormalRows] = refusalOfScores(meas)
            % The refusal rule of generate, applied to scores MEAS in the
            % form CmdStan receives them (the output of asTransmitted). It
            % uses no random number and nothing but the scores, so a test can
            % apply it to scores typed by hand, and it must agree with the
            % driver's recomputable record (PsyRATGamma1516Driver.
            % refusalRecord), which names the same three cases.
            %
            % A row is refused when its score is
            %   - not finite (NaN, Inf, -Inf), or
            %   - not positive (zero, including -0, or negative), or
            %   - positive but below realmin (2.2250738585072014e-308), the
            %     smallest normal double. CmdStan's data reader rejects such
            %     a value as "beyond numeric range" and every chain stops at
            %     once (owner's ruling of 2026-11-27, item 3).
            % realmin itself is accepted. One comparison covers all three
            % cases, because a NaN fails every comparison and a score at or
            % above realmin is positive: a row is kept exactly when its
            % score is finite and at least realmin.
            %
            % The boundary on the transmitted values (seven significant
            % digits): realmin is printed as 2.225074e-308, which reads back
            % above realmin and is kept. A raw score below realmin that
            % rounds up to that text (for example 2.2250738e-308) is
            % therefore kept too, and CmdStan reads it without complaint; a
            % raw score that prints as 2.225073e-308 or less is refused.
            % Under the writer's six-decimal branch every such tiny score is
            % printed as 0.000000 and is refused as not positive.
            %
            % Outputs (column vectors of the length of MEAS, and text):
            %   refusedRows      rows refused for any of the three reasons
            %   reason           '' when no row is refused; otherwise names
            %                    the case or cases found. The text of the
            %                    first two cases is the text generate gave
            %                    before the third case existed, so that a
            %                    recorded reason does not change for them.
            %   belowNormalRows  rows whose score is positive and below realmin
            meas = double(meas(:));
            refusedRows = ~(isfinite(meas) & meas >= realmin);
            belowNormalRows = meas > 0 & meas < realmin;
            % Rows refused for the first two cases (not finite or not
            % positive): refused rows that are not of the third case.
            oldCaseRows = refusedRows & ~belowNormalRows;
            parts = {};
            if any(oldCaseRows)
                parts{end + 1} = 'a transmitted score is not finite or not positive';
            end
            if any(belowNormalRows)
                parts{end + 1} = ['a transmitted score is positive but below the smallest normal double ' ...
                    '(realmin, 2.2250738585072014e-308), which CmdStan cannot read'];
            end
            reason = strjoin(parts, '; ');
            if isempty(parts), reason = ''; end
        end
    end
end

%==========================================================================
% local functions
%==========================================================================
function F = localFactor(sd, correlation)
% Lower factor F with F * F' = diag(sd) * correlation * diag(sd).
[L, flag] = chol(correlation, 'lower');
assert(flag == 0, 'PsyRATGamma1516Generator:hyper', 'A correlation matrix is not positive definite.');
F = diag(sd) * L;
end

function B = localCoefficientMatrix(hyper)
% Coefficients as the matrix B of the Stan program (lines 593 to 598):
% row 1 holds the intercepts, row j + 1 the coefficients of moderator term j;
% columns are the log mean of events 1 and 2, then the log residual SD of
% events 1 and 2. Stan stores the moderator coefficients interleaved:
% element 2 * j - 2 + e belongs to term j and event e.
nterm = numel(hyper.b_dim) / 2;
B = zeros(1 + nterm, 4);
B(1, :) = [hyper.b(:)', hyper.b_sigma(:)'];
for j = 1:nterm
    for e = 1:2
        B(j + 1, e) = hyper.b_dim(2 * j - 2 + e);
        B(j + 1, e + 2) = hyper.b_sigma_dim(2 * j - 2 + e);
    end
end
end

function [logMean, logSigma, fixed] = localPredictor(design, hyper, effects, index)
% Log mean and log residual SD of every row from the coefficients and the
% realized effects. FIXED (participants by 4) is the part that the
% coefficients and moderators determine.
fixed = [ones(design.nsub, 1), design.terms] * localCoefficientMatrix(hyper);
p = index.p; o = index.o; e = index.e; t = index.t;
at2 = @(M, row, col) M(sub2ind(size(M), row, col));
at3 = @(M, a, b, c) M(sub2ind(size(M), a, b, c));
logMean = at2(fixed, p, e) ...
    + at2(effects.person, p, e) ...
    + at2(effects.occasion, o, e) ...
    + at2(effects.trial, t, e) ...
    + at3(effects.personOccasion, p, o, e) ...
    + at3(effects.personTrial, p, t, e) ...
    + at3(effects.trialOccasion, t, o, e);
logSigma = at2(fixed, p, e + 2) + at2(effects.person, p, e + 2);
end

function localValidateHyper(hyper, design)
% Refuse a hyperparameter set that does not fit the design or is not a valid
% parameter value of the model.
id = 'PsyRATGamma1516Generator:hyper';
assert(isstruct(hyper) && isscalar(hyper), id, 'The hyperparameter set must be a scalar struct.');
for f = {'b', 'b_sigma', 'b_dim', 'b_sigma_dim'}
    assert(isfield(hyper, f{1}) && isnumeric(hyper.(f{1})) && isreal(hyper.(f{1})) && all(isfinite(hyper.(f{1})(:))), id, ...
        'The hyperparameter set needs a finite %s.', f{1});
end
assert(numel(hyper.b) == 2 && numel(hyper.b_sigma) == 2, id, 'Two intercepts per submodel are required.');
assert(numel(hyper.b_dim) == design.kdim && numel(hyper.b_sigma_dim) == design.kdim, id, ...
    'The design has %d moderator coefficients per submodel; the hyperparameter set has %d and %d.', ...
    design.kdim, numel(hyper.b_dim), numel(hyper.b_sigma_dim));
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
for b = 1:numel(blocks)
    sdName = ['sd_' blocks{b}]; corName = ['cor_' blocks{b}];
    assert(isfield(hyper, sdName) && isfield(hyper, corName), id, 'The hyperparameter set lacks %s or %s.', sdName, corName);
    sd = hyper.(sdName); R = hyper.(corName);
    assert(isnumeric(sd) && numel(sd) == dims(b) && all(isfinite(sd(:)) & sd(:) > 0), id, ...
        '%s must hold %d finite positive values.', sdName, dims(b));
    assert(isnumeric(R) && isequal(size(R), [dims(b) dims(b)]) && all(isfinite(R(:))) && ...
        max(abs(diag(R) - 1)) <= 1e-12 && max(max(abs(R - R'))) <= 1e-12, id, ...
        '%s must be a symmetric %d x %d matrix with a unit diagonal.', corName, dims(b), dims(b));
    [~, flag] = chol(R, 'lower');
    assert(flag == 0, id, '%s is not positive definite.', corName);
end
end

function localValidateEffects(effects, design)
% Refuse effects whose arrays do not have the sizes that the design implies.
id = 'PsyRATGamma1516Generator:effects';
assert(isstruct(effects) && isscalar(effects), id, 'The effects must be a scalar struct.');
expected = {'person', [design.nsub 4]; 'occasion', [design.nocc 2]; 'trial', [design.ntrl 2]; ...
    'personOccasion', [design.nsub design.nocc 2]; 'personTrial', [design.nsub design.ntrl 2]; ...
    'trialOccasion', [design.ntrl design.nocc 2]};
for k = 1:size(expected, 1)
    name = expected{k, 1};
    assert(isfield(effects, name), id, 'The effects lack the block %s.', name);
    value = effects.(name);
    assert(isnumeric(value) && isreal(value) && isequal(size(value), expected{k, 2}) && all(isfinite(value(:))), id, ...
        'The block %s must be a finite array of size %s.', name, mat2str(expected{k, 2}));
end
end

function density = localRowLogDensity(meas, shape, rate)
% Log density of each score under Gamma(shape, rate), all constants included:
% shape * log(rate) - log Gamma(shape) + (shape - 1) * log(score) - rate * score,
% which is gamma_lpdf(score | shape, rate) of the Stan program (line 490).
density = shape .* log(rate) - gammaln(shape) + (shape - 1) .* log(meas) - rate .* meas;
end

function localCheckSeed(seed)
% A seed that RandStream.create accepts and that this helper documents.
assert(isnumeric(seed) && isscalar(seed) && isfinite(seed) && seed >= 0 && seed < 2^32 && seed == fix(seed), ...
    'PsyRATGamma1516Generator:seed', 'A seed must be an integer from 0 to 2^32 - 1.');
end
