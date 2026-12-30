classdef TestGammaDifftrtSensitivityRefit < PsyRATTestBase
    % Live CmdStan comparison of the prior-sensitivity rows of the Gamma
    % analyses 15/16 with DIRECT REFITS under the alternative prior, at the
    % shipped sampler setting, through the production fit entry point.
    %
    % WHAT IT DOES. One two-occasion dataset is fitted three times with
    % analysis 15: under the default occasion-SD prior (the base fit) and
    % under two of the policy's six alternative priors (the refits), with
    % nothing else changed. From the base fit alone the sensitivity record
    % and table are made (psyrat_gamma_difftrt_sensitivity and
    % psyrat_gamma_difftrt_sensitivity_table). Each of the two alternative
    % rows of that table is then compared, cell by cell, with the main-table
    % numbers of the matching refit, by the statistics of the release
    % specification, section "P5 in detail":
    %   mean      the reweighted mean minus the refit mean, over the root of
    %             the sum of their squared standard errors;
    %   endpoint  with q the endpoint the reweighted row prints, the
    %             weighted fraction of base-fit draws at or below q minus the
    %             fraction of refit draws at or below q, over the root of the
    %             sum of the squared standard errors of the two fractions.
    % Standard errors are batch means over 40 batches in chain and draw
    % order; for a reweighted quantity, of the influence values of the ratio
    % estimator, w.*(h - mean)/mean(w) and w.*((h <= q) - F)/mean(w).
    %
    % WHICH CELLS DECIDE (specification, "Status of each cell"). A cell is
    %   not compared        when the base fit or the refit of its row does
    %                       not pass the gate of the analysis, or its row or
    %                       the cell itself is unavailable in the product;
    %   compared, not gated when it is printed and the k of its influence
    %                       values is at or above the validation bound of
    %                       the policy, or unavailable, on the reweighted
    %                       side or on the refit side (Ruling 2): reported,
    %                       decides nothing;
    %   gated               when both gates passed, it is printed, and that k
    %                       is below the bound on both sides. On the refit
    %                       side the influence values are the centered
    %                       draws: the fitted row of the refit's own table.
    % The statuses are fixed first, from the gate, availability and k
    % records, none of which uses a comparison. Then the family is every
    % statistic of every gated cell, M = 3 times their number, and the bound
    % is the two-sided critical value of the t distribution with 39 degrees
    % of freedom at level 0.007/M (5.117 at the specification's M = 810;
    % here M is at most 90, where it is 4.415). The statistics of a cell
    % that is not gated are still computed and written to comparison.csv,
    % as description.
    %
    % WHICH GATED CELLS CAN SHOW ANYTHING, AND THE NEGATIVE CONTROL. A gated
    % coefficient cell carries no information about the engine: in the
    % first run the reweighted and refit means of G and D for the
    % consistency universe were 0.8871 against 0.8878 and 0.8625 against
    % 0.8633, because the two priors move those coefficients by less than
    % the Monte Carlo error, so a missing redraw could not show there
    % (second pass of the unit 8b review, finding N3). Only the three
    % occasion components depend on the redraw directly. So the class
    % requires at least one gated OCCASION cell, and it requires proof that
    % this run had power, by a negative control that costs no fit: the same
    % table is computed once more from a record in which the redraw of the
    % two compared rows is replaced by the STORED occasion SDs and
    % correlation (the weights are applied; nothing is redrawn), which is
    % the invalid procedure the engine exists to avoid. The control's
    % three statistics against the same refit are formed for every cell,
    % and at least one of them must be BEYOND the bound for at least one
    % gated occasion cell. If none is, a missing redraw could not have been
    % seen in this run and its agreement shows nothing. The control uses
    % the bound of the real family; its statistics are not part of the
    % family. Both sets of statistics are in comparison.csv and summary.txt.
    %
    % WHEN THE CLASS IS GREEN. Only when the comparison is one the
    % specification would count and the run could have failed:
    %   testDirectRefitsAgreeWithTheSensitivityRows
    %       fails as INCOMPLETE, NOT A P5 RESULT, with the gate reasons, if
    %       the gate of any of the three fits did not pass; fails as NOT
    %       EVALUATED if no cell is gated, or if no occasion cell is gated;
    %       fails as NO POWER if the negative control is not beyond the
    %       bound in any gated occasion cell; and fails if a statistic of a
    %       gated cell exceeds the bound.
    %   testEveryFitRanAtTheShippedSettingAndPassedItsGate
    %       checks, per fit, that CmdStan was run with the shipped sampler
    %       setting as the production entry point applies it, and reports
    %       each gate verdict with the divergences per chain.
    % The first run of this class (2026-11-19, 12 participants and 336
    % scores, 300 warm-up iterations) had an agreement that "passed" while
    % all three gates failed; that outcome is no longer possible.
    %
    % THE DESIGN, AND THE EVIDENCE FOR IT. 80 participants, 2 occasions, 50
    % trials per cell in both events, one moderator: 16,000 scores, the
    % "balanced" cell of the specification's Stage P (the owner's stated
    % minimum). It is the only design for which a fit at the shipped setting
    % has been shown to pass the gate: fit def_run15_a of the audit of
    % existing fits (audit-existing-fits/RESULTS.md of the release folder)
    % had no divergence and no failing row among 1,543 gated quantities at
    % 8,000 draws. LIMITS OF THAT EVIDENCE: one fit of one dataset and one
    % seed; plain CmdStan with a program whose parameters, model and
    % generated quantities are those of the emitted program but which lacks
    % the joint log-likelihood rows, so three gated rows were never
    % measured; the default prior only, so nothing is known about a refit
    % under an alternative prior; and a DIFFERENT DATASET from this test's,
    % which draws fresh data from the same generator
    % (PsyRATGammaDynamicTwoFacetRecovery, its 'few_occasions' planted
    % values) at the same size. No smaller design has evidence of passing
    % the gate. Two earlier fits of a 24-participant design (about 5,300
    % scores) at the shipped setting had no divergence and no raw program
    % column below the R-hat and effective-sample-size thresholds, but the
    % gate on the reported quantities was never run on them.
    % WHY NOT SMALLER. In the first run the divergent transitions (257, 222
    % and 32 of 8,000) sat where the person SDs of the log residual SD were
    % near zero: with 12 participants and 28 trials per participant and
    % event the posterior of those SDs reaches zero, the usual funnel of a
    % hierarchical SD. A design must keep the variance components away from
    % zero to pass the divergence criterion.
    %
    % THE SAMPLER SETTING is the shipped one, read from
    % psyrat_gamma_difftrt_policy (P.sampler: chains, warm-up and sampling
    % iterations) and passed to psyrat_computevarcomp, the production fit
    % entry point. The adaptation target, the maximum tree depth and the
    % initialization radius are NOT passed: for a Gamma 15/16 fit the entry
    % point applies them itself, and the test then checks, from the
    % arguments the capture recorded for each fit, that all six values are
    % the policy's.
    %
    % WHICH TWO ALTERNATIVES, AND WHAT TO EXPECT. A cell can decide only if
    % the k of its influence values is below the validation bound on both
    % sides. In the unit 8b statistical review's simulation of this
    % comparison in the prior-dominated limit (reviews/
    % UNIT08B_REVIEW_STATS.md, attack 8; a simulation, not real fits) that
    % held for the occasion components in 88% of the replicates for
    % half-normal(0.10), in 83% for half-normal(0.05), and in none for
    % half-t(3, 0.10); half-normal(0.25) and half-t(3, 0.10) have a weight k
    % near 0.5 and the two wide half-t rows are rarely available at all. So
    % the test compares alternatives 5 and 6, the only rows whose cells can
    % be gated.
    %   Row 5, half-normal(0.10): expected available and gated. In the first
    %   run it had a Kish effective sample size of 86% of the draws and 5
    %   cells below the k bound.
    %   Row 6, half-normal(0.05): expected to be gated ONLY IF the realized
    %   occasion effects are small. Its Kish effective sample size was about
    %   a third of the draws in the review's simulation, but 11.5% with no
    %   printed cell in the first run, where the posterior of one occasion SD
    %   sat near 0.23; the unit 8a review found it below 10% in every set
    %   when the occasion SDs are near 0.3. With two occasions the realized
    %   effects are two draws per event, so this cannot be known before the
    %   run; summary.txt prints the realized sums of squares.
    % At least one gated occasion cell overall is required (above); the
    % count per row and per kind of cell is reported, not required. The
    % second pass of the review expects both rows to be gated at this
    % design if the fits are clean and the realized effects are of the
    % planted size (its scenario: Kish 98% and 73%, weight k near zero),
    % and it puts the smallest relative shift of an occasion mean that the
    % bound can detect at about 20% to 25%: a missing redraw (57% and a
    % factor of 3 in the design evidence) is far beyond that, a 10% error
    % in the weights or the grid is not.
    %
    % RUN TIME. About 65 to 80 minutes, three fits one after the other with
    % 4 chains each (never more than 4 CmdStan processes). Basis: two
    % earlier plain-CmdStan fits of this design at this setting took 1,024
    % to 1,214 seconds for the slowest chain (compiled with --O1; whether
    % the toolbox build matches is not known), so about 52 to 60 minutes of
    % sampling. Reading the chains, stansummary and the capture inside the
    % entry point were not measured at this size (55 seconds at 336 scores);
    % 2 to 5 minutes per fit is an estimate. The three gates, records and
    % tables add about 5 minutes (8 seconds per gate call at this size in
    % the audit).
    %
    % RUNS ONLY WHEN ASKED. runFeatureValidationSuite selects every class in
    % tests/integration, and this one fits for more than an hour. It runs
    % only when PSYRAT_GAMMA_SENSITIVITY_REFIT_RUN is '1'; otherwise the class
    % setup stops at an ASSUMPTION, before the CmdStan dependency check, so
    % both tests are reported as not run (Incomplete), never as passed or
    % failed, also on a machine without CmdStan (the pattern of
    % TestGammaDifftrtRenewalBattery). From the repository root, in MATLAB:
    %     setenv('PSYRAT_GAMMA_SENSITIVITY_REFIT_RUN','1');
    %     setenv('PSYRAT_GAMMA_SENSITIVITY_REFIT_DIR','<durable folder>');
    %     [ok,r] = runAllUnitTests('Select','TestGammaDifftrtSensitivityRefit','Verbose',true);
    %     setenv('PSYRAT_GAMMA_SENSITIVITY_REFIT_RUN','');
    % Once asked, a missing dependency or a missing evidence folder FAILS.
    %
    % EVIDENCE. Set PSYRAT_GAMMA_SENSITIVITY_REFIT_DIR to a durable folder
    % that exists and is not inside the temporary folder (tempdir, or /tmp on
    % macOS and Linux). Once the class is asked to run it refuses, by
    % assertion, to run without one. It writes there, in a new dated
    % subfolder: data.csv; per fit, the CmdStan output folder and
    % evidence.mat (the recorded sampler arguments and arrays, the design
    % counts, the full gate record; not the whole result, which is several
    % hundred megabytes in MATLAB's file format); sensitivity.mat (the
    % record and the tables); comparison.csv (one line per cell and
    % alternative, with the real and the control statistics); and
    % summary.txt, which says how many cells were GATED, by kind, and how
    % many only DESCRIBED or not compared, the family size and bound, the
    % real and control statistics of every gated occasion cell, per fit the
    % sampler arguments, divergences per chain and gate
    % verdict, and the record's descriptive comparison of the stored
    % occasion SDs and correlation with their redraw under the fitted prior
    % (recorded, not a verdict).
    %
    % READINGS, marked for the owner. (1) The 40 batches are 10 per chain of
    % equal length, so no batch crosses a chain boundary. (2) The 0.007, the
    % 39 and the 40 are constants of the validation that the policy does not
    % hold; they are stated here with their source. (3) The class requires
    % all three gates to pass, although by the specification a failed refit
    % makes only its own row "not compared".
    %
    % THE POLICY. As in tests/TestGammaDifftrtSensitivity.m: if the
    % installed policy does not hold the sensitivity numbers, the proposed
    % values are passed through the test seam and the summary says so.

    properties (Constant)
        %The two alternatives, by their place in the policy's list:
        %5 = half-normal of scale 0.10, 6 = half-normal of scale 0.05 (class
        %header, "WHICH TWO ALTERNATIVES").
        Rows = [5 6]
        %The design (class header): participants, trials per cell by event.
        NParticipants = 80
        TrialsPerCell = [50 50]
        Seeds = [20261141 20261142 20261143]      %base fit, refit 1, refit 2
        DataSeed = 20261140
        %Constants of the P5 validation (specification, "Statistics of a
        %gated cell" and "Family and threshold").
        Batches = 40
        DegreesOfFreedom = 39
        FamilyLevel = 0.007
        DirEnv = 'PSYRAT_GAMMA_SENSITIVITY_REFIT_DIR'
        RunEnv = 'PSYRAT_GAMMA_SENSITIVITY_REFIT_RUN'     %'1' opts in (class header)
        CapEnv = 'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'
        RecordEnv = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'
    end

    properties
        Evidence    %everything the two tests share, made once in the class setup
    end

    methods (TestClassSetup)
        function fitAndCompare(t)
            %OPT IN FIRST (class header, "RUNS ONLY WHEN ASKED"). An
            %assumption, not an assertion: without the variable the class is
            %filtered (Incomplete) in an ordinary runFeatureValidationSuite
            %run. It comes before the dependency check so that a machine
            %without CmdStan also filters the class instead of failing it.
            %It is the first statement of this one setup method, because
            %MATLAB does not fix the order of several TestClassSetup methods
            %of one class.
            t.assumeEqual(getenv(t.RunEnv),'1', ...
                ['The refit test runs only when asked: set ' t.RunEnv ' to 1 (class header).']);

            p = PsyRATCmdStanDependencySetup.resolvePaths(t.projectRoot());
            t.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan) && isfolder(p.mpm), ...
                'The refit test needs CmdStan, the bundled MatlabStan, and MatlabProcessManager.');
            addpath(genpath(p.matlabstan)); addpath(genpath(p.mpm));
            setenv('PSYRAT_TEST_CMDSTAN_PATH',p.cmdstan); setenv('STAN_HOME',p.cmdstan);

            %Once asked, a durable evidence folder is a hard requirement: the
            %run costs more than an hour, and its evidence must survive it.
            base_dir = getenv(t.DirEnv);
            t.assertNotEmpty(base_dir,['Set ' t.DirEnv ' to a durable folder for the evidence.']);
            t.assertTrue(isfolder(base_dir),[t.DirEnv ' does not name an existing folder.']);
            t.assertFalse(localInsideTemporaryFolder(base_dir), ...
                [t.DirEnv ' is inside the temporary folder; the evidence must be durable.']);
            folder = fullfile(base_dir,['sensitivity_refit_' ...
                char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
            t.assertFalse(isfolder(folder),'The evidence folder already exists.');
            mkdir(folder);
            fprintf('Evidence: %s\n',folder);

            %No recording files; a wall cap of six hours per fit, so that a
            %hang fails the test and not the session (a fit was expected to
            %take about 20 minutes; on a cluster node fits took more than an
            %hour); one thread per chain.
            values = {t.RecordEnv,''; t.CapEnv,'21600'; 'STAN_NUM_THREADS','1'};
            for k = 1:size(values,1)
                old = getenv(values{k,1});
                t.addTeardown(@() setenv(values{k,1},old));
                setenv(values{k,1},values{k,2});
            end

            %---- the shipped sampler setting, from the policy
            [P,installed] = localPolicy();
            shipped = P.sampler;

            %---- the data: the generator of the recovery tests at the
            %balanced design, with fresh data (class header)
            c = PsyRATGammaDynamicTwoFacetRecovery.configuration('few_occasions',false);
            c.nsub = t.NParticipants; c.nocc = 2; c.ntrl = t.TrialsPerCell;
            c.dataSeed = t.DataSeed;
            [data,truth] = PsyRATGammaDynamicTwoFacetRecovery.simulate(c);
            writetable(data,fullfile(folder,'data.csv'));
            %realized occasion effects (occasions by events, log scale) and
            %their sums of squares, the statistic the weights depend on
            occ = truth.facetEffects{1};
            realized_S = sum(occ.^2,1);

            %---- the base fit, its gate, its record and its table
            E = struct('folder',folder,'installed',installed,'rows',t.Rows, ...
                'shipped',shipped,'nscores',height(data),'realized_S',realized_S, ...
                'planted_occasion_sd',c.sd(2,:));
            started = tic;
            base = localFit(data,c,[],t.Seeds(1),shipped,fullfile(folder,'base'));
            E.seconds_fit = toc(started);
            E.fit(1) = localFitFacts('base fit',base,fullfile(folder,'base'));
            [E.rec,E.T] = localRecordAndTable(base,P,installed);
            t.assertEqual(E.rec.status,'computed',strjoin(E.rec.reasons,'; '));
            t.assertTrue(any(strcmp(E.T.status,{'completed','test_override'})), ...
                ['Base table: ' E.T.status ' ' strjoin(E.T.reasons,'; ')]);
            order_base = localChainOrder(t,base);

            %---- the in-run negative control (class header): the same table
            %from a record in which the redraw of the two compared rows is
            %replaced by the STORED occasion SDs and correlation. The weights
            %are applied; nothing is redrawn. It costs no fit. The edited
            %record no longer matches its content digest, so the table is
            %made through the explicit test seam unbound_record_for_test,
            %which the table reports as 'test_override' (never 'completed');
            %without the seam it would be 'record_stale:content'.
            stored_theta = [localNumeric(base.out.sd_occ{1}),localNumeric(base.out.cor_o{1})];
            rec_control = E.rec;
            for j = t.Rows
                rec_control.theta(:,:,j) = stored_theta;
            end
            E.T_control = localTable(base,rec_control,P,installed,true);
            t.assertEqual(E.T_control.status,'test_override', ...
                ['Control table: ' E.T_control.status ' ' strjoin(E.T_control.reasons,'; ')]);
            clear base rec_control   %a result of this size is large; only its order is needed below

            %---- the two refits, each under one alternative prior
            numbers = psyrat_gamma_difftrt_sensitivity('policy_numbers',P);
            lines = cell(0,1);
            for m = 1:numel(t.Rows)
                j = t.Rows(m);
                prior = E.rec.alternatives(j);
                name = sprintf('refit_%d',j);
                started = tic;
                refit = localFit(data,c,prior,t.Seeds(1+m),shipped,fullfile(folder,name));
                E.seconds_fit(end+1) = toc(started);
                E.fit(1+m) = localFitFacts(sprintf('refit for row %d',j),refit,fullfile(folder,name));
                [recR,TR] = localRecordAndTable(refit,P,installed);
                t.assertEqual(recR.status,'computed',strjoin(recR.reasons,'; '));
                %the refit must have been made under the alternative, and its
                %own fitted row is the refit side of the comparison
                t.assertEqual(recR.fitted_prior.family,prior.family);
                t.assertEqual(recR.fitted_prior.scale,prior.scale);
                t.assertTrue(any(strcmp(TR.status,{'completed','test_override'})), ...
                    ['Refit table: ' TR.status ' ' strjoin(TR.reasons,'; ')]);
                E.TR{m} = TR;
                E.cmp_refit{m} = recR.fitted_redraw_comparison_descriptive;
                %the gate of the base fit and of this refit decide whether
                %the cells of this row are compared at all
                gate_reason = '';
                if ~E.fit(1).gate_passed
                    gate_reason = ['gate_base:' strjoin(E.fit(1).gate_codes,',')];
                elseif ~E.fit(1+m).gate_passed
                    gate_reason = ['gate_refit:' strjoin(E.fit(1+m).gate_codes,',')];
                end
                lines = [lines; localCompare(t,order_base,localChainOrder(t,refit), ...
                    E.T.rows(j+1),E.T_control.rows(j+1),TR.rows(1),j, ...
                    numbers.validation_influence_khat_max,gate_reason)]; %#ok<AGROW>
                clear refit
            end
            C = struct2table(vertcat(lines{:}));

            %---- the family and the bound: fixed from the statuses alone,
            %before any statistic is read (specification, "the order is")
            gated = strcmp(C.status,'gated');
            E.M = 3*nnz(gated);
            E.bound = NaN;
            if E.M > 0
                alpha = t.FamilyLevel/E.M;
                nu = t.DegreesOfFreedom;
                %two-sided t critical value: nu/(nu + T^2) is Beta(nu/2, 1/2)
                E.bound = sqrt(nu*(1/betaincinv(alpha,nu/2,1/2) - 1));
            end
            %The negative control "exceeds" for a cell when at least one of
            %its three statistics is beyond the bound. Positive form: an
            %unavailable statistic or an unavailable bound never exceeds.
            zc = abs([C.control_z_mean C.control_z_lower C.control_z_upper]);
            C.control_exceeds_bound = any(zc > E.bound,2);
            occasion = strcmp(C.kind,'occasion');
            E.n_gated_occasion = nnz(gated & occasion);
            E.n_control_exceeds = nnz(gated & occasion & C.control_exceeds_bound);
            E.C = C;
            writetable(C,fullfile(folder,'comparison.csv'));
            rec = E.rec; T = E.T; TR = E.TR; T_control_stored_theta = E.T_control; %#ok<NASGU>
            save(fullfile(folder,'sensitivity.mat'),'rec','T','TR','T_control_stored_theta','-v7.3');
            t.Evidence = E;

            %---- the summary: printed, and written to summary.txt
            described = strcmp(C.status,'compared_not_gated');
            skipped = strcmp(C.status,'not_compared');
            all_gates = all([E.fit.gate_passed]);
            L = {};
            L{end+1} = sprintf(['Design: %d participants, 2 occasions, %d and %d trials per cell, ' ...
                '%d scores. Policy holds the sensitivity numbers: %d. Fits took %s seconds.'], ...
                t.NParticipants,t.TrialsPerCell(1),t.TrialsPerCell(2),E.nscores,installed, ...
                num2str(round(E.seconds_fit)));
            L{end+1} = sprintf(['Realized occasion effects: sums of squares %.4f (event 1) and ' ...
                '%.4f (event 2); planted occasion SDs %.2f and %.2f (log scale).'], ...
                realized_S(1),realized_S(2),c.sd(2,1),c.sd(2,2));
            if ~all_gates
                L{end+1} = ['INCOMPLETE, NOT A P5 RESULT: the gate of at least one fit did not ' ...
                    'pass. By the specification the cells of such a fit are "not compared".'];
            end
            L{end+1} = sprintf(['CELLS: %d gated (they decide), %d compared but not gated ' ...
                '(described only), %d not compared, of %d.'], ...
                nnz(gated),nnz(described),nnz(skipped),height(C));
            if nnz(gated) == 0
                L{end+1} = 'NO CELL IS GATED: the comparison was NOT EVALUATED. That is never a pass.';
            end
            L{end+1} = sprintf(['GATED CELLS BY KIND: %d coefficient, %d occasion, %d SEM. Only the ' ...
                'occasion cells can show a missing redraw.'], ...
                nnz(gated & strcmp(C.kind,'coefficient')),E.n_gated_occasion, ...
                nnz(gated & strcmp(C.kind,'sem')));
            if E.n_gated_occasion == 0
                L{end+1} = ['NO OCCASION CELL IS GATED: the redraw was NOT EVALUATED. ' ...
                    'That is never a pass.'];
            end
            L{end+1} = sprintf(['NEGATIVE CONTROL (stored occasion SDs and correlation in place of ' ...
                'the redraw, same weights): beyond the bound in %d of %d gated occasion cells.'], ...
                E.n_control_exceeds,E.n_gated_occasion);
            if E.n_gated_occasion > 0 && E.n_control_exceeds == 0
                L{end+1} = ['NO POWER: the control is not beyond the bound in any gated occasion ' ...
                    'cell, so this run could not have shown a missing redraw. That is never a pass.'];
            end
            for r = reshape(find(gated & occasion),1,[])
                L{end+1} = sprintf(['   row %d %-20s real %6.2f %6.2f %6.2f | control %7.2f %7.2f ' ...
                    '%7.2f  (mean, lower, upper)'],C.alternative(r),C.quantity{r},C.z_mean(r), ...
                    C.z_lower(r),C.z_upper(r),C.control_z_mean(r),C.control_z_lower(r), ...
                    C.control_z_upper(r)); %#ok<AGROW>
            end
            for f = 1:numel(E.fit)
                F = E.fit(f);
                L{end+1} = sprintf(['%s: gate passed %d (%s); divergent per chain %s; adapted step ' ...
                    'sizes %s; largest tree depth %d'],F.name,F.gate_passed, ...
                    strjoin(F.gate_codes,', '),mat2str(F.divergent_per_chain), ...
                    mat2str(F.stepsize_adapted,3),F.max_treedepth_reached); %#ok<AGROW>
                L{end+1} = sprintf(['   sampler arguments recorded: %d chains, %d warm-up, %d ' ...
                    'sampling, adaptation target %.3g, maximum tree depth %d, initialization ' ...
                    'radius %.3g; equal to the shipped setting: %d'],F.args.nchains, ...
                    F.args.num_warmup,F.args.num_samples,F.args.adapt_delta, ...
                    F.args.max_treedepth,F.args.init,localIsShipped(F.args,shipped)); %#ok<AGROW>
            end
            for m = 1:numel(t.Rows)
                j = t.Rows(m);
                row = E.T.rows(j+1);
                in = C.alternative == j;
                L{end+1} = sprintf(['Row %d, %s: available %d (%s), Kish %.1f%% of the draws, ' ...
                    'weight k %.2f; gated %d, described only %d, not compared %d'],j,row.label, ...
                    row.available,strjoin(row.reasons,', '),100*row.kish_fraction, ...
                    row.weight_khat,nnz(in & gated),nnz(in & described),nnz(in & skipped)); %#ok<AGROW>
            end
            kinds = {'coefficient','occasion','sem'};
            for k = 1:3
                in = strcmp(C.kind,kinds{k});
                L{end+1} = sprintf('%-12s gated %d, described only %d, not compared %d',kinds{k}, ...
                    nnz(in & gated),nnz(in & described),nnz(in & skipped)); %#ok<AGROW>
            end
            z = abs([C.z_mean C.z_lower C.z_upper]);
            L{end+1} = sprintf(['Family M = %d statistics, bound %.3f; largest |statistic|: ' ...
                'gated %.2f, not gated (description only) %.2f'],E.M,E.bound, ...
                localMax(z(gated,:)),localMax(z(~gated & all(isfinite(z),2),:)));
            L{end+1} = ['Stored occasion SDs and correlation against their redraw under the ' ...
                'fitted prior, z_paired (recorded, NOT A VERDICT; no bound is set):'];
            L{end+1} = ['   columns: mean, fraction at or below the pooled lower endpoint, ' ...
                'the same for the upper'];
            fits = [{E.rec.fitted_redraw_comparison_descriptive},E.cmp_refit];
            for f = 1:numel(fits)
                L = [L,localComparisonLines(E.fit(f).name,fits{f})]; %#ok<AGROW>
            end
            fprintf('\n%s\n',strjoin(L,newline));
            fid = fopen(fullfile(folder,'summary.txt'),'w');
            t.assertGreaterThan(fid,0,'Cannot write summary.txt.');
            fprintf(fid,'%s\n',strjoin(L,newline));
            fclose(fid);
        end
    end

    methods (Test)

        function testDirectRefitsAgreeWithTheSensitivityRows(t)
            %Green only for a comparison the specification would count and
            %that could have failed: all three gates passed, at least one
            %occasion cell gated, the negative control beyond the bound in a
            %gated occasion cell, and every statistic of every gated cell
            %within the bound.
            E = t.Evidence;
            C = E.C;
            failed = E.fit(~[E.fit.gate_passed]);
            why = arrayfun(@(f) sprintf('%s: %s (divergent per chain %s)',f.name, ...
                strjoin(f.gate_codes,', '),mat2str(f.divergent_per_chain)),failed, ...
                'UniformOutput',false);
            t.assertEmpty(failed,['INCOMPLETE, NOT A P5 RESULT. The gate did not pass for: ' ...
                strjoin(why,'; ') '. By the specification the cells of such a fit are not ' ...
                'compared, so no agreement is claimed. See summary.txt.']);
            gated = strcmp(C.status,'gated');
            t.assertGreaterThan(nnz(gated),0, ...
                ['NOT EVALUATED: no cell is gated (printed, with influence k below the validation ' ...
                'bound on both sides). That is never a pass.']);
            %A gated coefficient cell says nothing about the redraw: the two
            %priors move G and D by less than the Monte Carlo error. Only an
            %occasion component can show a missing redraw.
            t.assertGreaterThan(E.n_gated_occasion,0,sprintf( ...
                ['NOT EVALUATED FOR THE REDRAW: %d cell(s) are gated but none is an occasion ' ...
                'component. That is never a pass.'],nnz(gated)));
            %The negative control proves the run had power: the same cells
            %computed without the redraw must be beyond the bound somewhere.
            t.assertGreaterThan(E.n_control_exceeds,0,sprintf( ...
                ['NO POWER: with the stored occasion SDs and correlation in place of the redraw ' ...
                '(weights applied) no statistic of the %d gated occasion cell(s) is beyond the ' ...
                'bound %.3f. A missing redraw could not have been seen in this run, so its ' ...
                'agreement shows nothing. See summary.txt.'],E.n_gated_occasion,E.bound));
            for r = reshape(find(gated),1,[])
                for name = {'z_mean','z_lower','z_upper'}
                    z = C.(name{1})(r);
                    %positive form: an unavailable statistic never passes
                    t.verifyTrue(abs(z) <= E.bound,sprintf( ...
                        'Row %d, %s, %s: statistic %.3f against the bound %.3f (M = %d).', ...
                        C.alternative(r),C.quantity{r},name{1},z,E.bound,E.M));
                end
            end
            %Which rows and classes of cell were evaluated is reported, not
            %asserted: the completion rule by class is open for the owner.
            for j = E.rows
                t.log(sprintf('row %d cells gated: %d',j,nnz(gated & C.alternative == j)));
            end
            for kind = {'coefficient','occasion','sem'}
                t.log(sprintf('%s cells gated: %d',kind{1},nnz(gated & strcmp(C.kind,kind{1}))));
            end
        end

        function testEveryFitRanAtTheShippedSettingAndPassedItsGate(t)
            %Per fit: CmdStan was run with the shipped sampler setting (as
            %recorded by the capture from the fit itself, with CmdStan's own
            %echo checked by the capture), and the gate of analysis 15
            %passed. The divergences per chain are in the message because a
            %divergence is the failure this design was chosen to avoid.
            E = t.Evidence;
            for f = 1:numel(E.fit)
                F = E.fit(f);
                t.verifyTrue(localIsShipped(F.args,E.shipped),sprintf( ...
                    ['%s was not run at the shipped setting: %d chains, %d warm-up, %d sampling, ' ...
                    'target %.3g, depth %d, radius %.3g.'],F.name,F.args.nchains, ...
                    F.args.num_warmup,F.args.num_samples,F.args.adapt_delta, ...
                    F.args.max_treedepth,F.args.init));
                t.verifyTrue(F.gate_passed,sprintf('%s: gate not passed: %s; divergent per chain %s.', ...
                    F.name,strjoin(F.gate_codes,', '),mat2str(F.divergent_per_chain)));
            end
        end
    end
end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function [P,installed] = localPolicy()
%The installed policy when it holds the sensitivity numbers; otherwise the
%installed policy plus the values proposed for it (design/unit08b_policy.diff
%of the release folder).
P = psyrat_gamma_difftrt_policy();
[~,missing] = psyrat_gamma_difftrt_sensitivity('policy_numbers',P);
installed = isempty(missing);
if ~installed
    P.sensitivity.kish_fraction_min = 0.10;
    P.sensitivity.weight_khat_max = 0.7;
    P.sensitivity.influence_khat_max = 0.5;
    P.sensitivity.ess_endpoint_min = 1000;
    P.sensitivity.validation_influence_khat_max = 0.25;
    P.sensitivity.quadrature_shell_max = 1e-6;
    P.sensitivity.quadrature_logweight_change_max = 1e-3;
end
end

function rel = localFit(data,c,prior,seed,shipped,folder)
%One fit of analysis 15 through the production entry point at the shipped
%setting. Chains, warm-up and sampling iterations come from the policy. The
%adaptation target, the maximum tree depth and the initialization radius are
%NOT passed: the entry point applies them itself for a Gamma 15/16 fit, and
%localIsShipped later checks what CmdStan was given. prior is [] for the
%default occasion-SD prior, or a struct with the family and scale of an
%alternative (the engine's names are the names priors.gamma takes).
mkdir(folder);
gp = struct('dynamic_trt_tail_scale',c.tailScale);
if ~isempty(prior)
    gp.dynamic_trt_occ_sd_family = prior.family;
    gp.dynamic_trt_occ_sd_scale = prior.scale;
end
rel = psyrat_computevarcomp('data',data,'family','gamma','gammascale',2, ...
    'diffest',2,'diffrescor',1,'dynrel',2,'sserrvar',1, ...
    'engine',1,'withinchain',shipped.withinchain,'chains',shipped.nchains, ...
    'warmup',shipped.num_warmup,'sampling',shipped.num_samples,'seed',seed, ...
    'verbose',1,'showgui',1, ...
    'priors',struct('gamma',gp),'cmdstanoutdir',fullfile(folder,'cmdstan'));
end

function F = localFitFacts(name,rel,folder)
%What the test needs to keep of one fit, and what a diagnosis needs later:
%the sampler arguments the capture recorded, the divergences per chain, the
%adapted step sizes, the largest tree depth reached, and the gate verdict.
%Written to evidence.mat in the fit's folder with the full gate record and
%the capture's sampler record; the whole result is not saved.
sd = rel.out.sampler_diag{1};
G = psyrat_gamma_difftrt_gate(rel,struct('ngrid',2));     %default selection, two-node grid
F = struct('name',name,'gate_passed',isequal(G.analysis15.passed,true), ...
    'gate_codes',{reshape(G.analysis15.codes,1,[])}, ...
    'args',sd.args,'divergent_per_chain',reshape(sum(sd.divergent,1),1,[]), ...
    'stepsize_adapted',reshape(sd.stepsize_adapted,1,[]), ...
    'max_treedepth_reached',max(sd.treedepth(:)));
facts = F; sampler_diag = sd; gate = G; design = rel.out.gamma_difftrt_design{1}; %#ok<NASGU>
settings = struct('seed',rel.seed,'nchains',rel.nchains,'nwarmup',rel.nwarmup, ...
    'nsampling',rel.nsampling,'priors_gamma',rel.priors.gamma); %#ok<NASGU>
save(fullfile(folder,'evidence.mat'),'facts','sampler_diag','gate','design','settings','-v7.3');
end

function tf = localIsShipped(args,shipped)
%True when the sampler arguments recorded from a fit are the shipped setting
%of the policy: chains, warm-up and sampling iterations, adaptation target,
%maximum tree depth and initialization radius. Written in the positive form:
%a missing or non-numeric argument is not the shipped setting.
pairs = {'nchains','nchains'; 'num_warmup','num_warmup'; 'num_samples','num_samples'; ...
    'adapt_delta','adapt_delta'; 'max_treedepth','max_treedepth'; 'init','init_radius'};
tf = true;
for k = 1:size(pairs,1)
    ok = isfield(args,pairs{k,1}) && isnumeric(args.(pairs{k,1})) && ...
        isscalar(args.(pairs{k,1})) && ...
        abs(double(args.(pairs{k,1})) - shipped.(pairs{k,2})) <= 1e-12;
    tf = tf && ok;
end
end

function order = localChainOrder(t,rel)
%Iterations-by-chains matrix of the stored row of each draw of stratum 1,
%from the verified draw index: a series x in the stored order is x(order) in
%chain order.
n = size(rel.out.r_occ{1},1);
binding = struct('stratum',1);
binding.order_source = rel.out.b{1};
[order,ok,why] = psyrat_gamma_difftrt_chainorder((1:n)',rel.out.draw_index{1},binding);
t.assertTrue(ok,['Chain order is unavailable: ' why]);
end

function [rec,T] = localRecordAndTable(rel,P,installed)
%Record and table of stratum 1 at the default selection, with the draws.
if installed
    rec = psyrat_gamma_difftrt_sensitivity(rel,1);
else
    rec = psyrat_gamma_difftrt_sensitivity(rel,1,P);
end
T = localTable(rel,rec,P,installed);
end

function T = localTable(rel,rec,P,installed,unbound)
%The table of stratum 1 at the default selection from a given record, with
%the draws and the normalized weights of every computed cell. unbound = true
%(the negative control only) passes the test seam unbound_record_for_test,
%which accepts a record edited after it was made.
opts = struct('return_draws',true);
if ~installed
    opts.policy = P;
end
if nargin > 4 && unbound
    opts.unbound_record_for_test = true;
end
T = psyrat_gamma_difftrt_sensitivity_table(rel,1,[],rec,opts);
end

function tf = localInsideTemporaryFolder(folder)
%True when FOLDER is, or lies inside, MATLAB's tempdir or (on macOS and
%Linux) /tmp. Paths are compared after resolving symbolic links (on macOS
%/tmp and /var are links into /private), each with a trailing separator so
%that a sibling such as /tmpdata is not read as inside /tmp.
canon = @(f) [char(java.io.File(char(f)).getCanonicalPath()) filesep];
roots = {tempdir};
if isunix
    roots{end+1} = '/tmp';
end
here = canon(folder);
tf = false;
for k = 1:numel(roots)
    if isfolder(roots{k}) && startsWith(here,canon(roots{k}))
        tf = true;
    end
end
end

function v = localNumeric(v)
%A stored field as a numeric array (the fit stores num2cell of the draws).
if iscell(v)
    v = cell2mat(v);
end
v = double(v);
end

function z = localStatistics(t,W,R,order_base,order_refit)
%The three statistics of one cell, [mean, lower endpoint, upper endpoint]:
%a weighted cell W of a table of the base fit (draws and weights in the
%stored order of the base fit) against the fitted-row cell R of the refit's
%table. Specification, "Statistics of a gated cell".
w = W.weights/mean(W.weights);
h = W.draws;
x = R.draws;
z = NaN(1,3);
%mean
se_w = localBatchSe(t,w.*(h - W.estimate(1)),order_base);
se_x = localBatchSe(t,x,order_refit);
z(1) = (W.estimate(1) - mean(x))/sqrt(se_w^2 + se_x^2);
%the two endpoints the weighted cell computed
for e = 1:2
    q = W.estimate(1+e);
    below_w = double(h <= q);
    below_x = double(x <= q);
    F_w = mean(w.*below_w);
    F_x = mean(below_x);
    se_w = localBatchSe(t,w.*(below_w - F_w),order_base);
    se_x = localBatchSe(t,below_x,order_refit);
    z(1+e) = (F_w - F_x)/sqrt(se_w^2 + se_x^2);
end
end

function lines = localCompare(t,order_base,order_refit,row,control,fitted,j,k_bound,gate_reason)
%One line per cell: the status and the three statistics of alternative row j
%of the base table (row) against the fitted row of the refit's table
%(fitted), and the same three statistics for the negative control (control:
%row j of the table made with the stored occasion SDs and correlation in
%place of the redraw). gate_reason is '' when the base fit and this refit
%passed their gates; otherwise every cell of the row is "not compared" for
%that reason. The statistics are computed whenever both sides have numbers,
%whatever the status, so that a cell that does not decide is still described.
kinds = [repmat({'coefficient'},1,6),repmat({'occasion'},1,3),repmat({'sem'},1,6)];
ncell = numel(fitted.cells);
lines = cell(ncell,1);
for c = 1:ncell
    L = struct('alternative',j,'label',row.label,'quantity',fitted.cells(c).name,'kind','', ...
        'status','not_compared','reason','','mean_reweighted',NaN,'mean_refit',NaN, ...
        'z_mean',NaN,'z_lower',NaN,'z_upper',NaN,'khat_reweighted',NaN,'khat_refit',NaN, ...
        'control_mean',NaN,'control_z_mean',NaN,'control_z_lower',NaN,'control_z_upper',NaN);
    if strncmp(L.quantity,'occasion.',9)
        L.kind = 'occasion';
    elseif strncmp(L.quantity,'SEM',3)
        L.kind = 'sem';
    else
        L.kind = 'coefficient';
    end
    t.assertEqual(L.kind,kinds{c},'The policy''s order of the fifteen quantities changed.');
    R = fitted.cells(c);
    L.mean_refit = R.estimate(1);
    L.khat_refit = R.khat_influence;
    has_numbers = false;
    if ~row.available
        L.reason = ['row:' strjoin(row.reasons,',')];
    elseif isempty(R.draws) || ~all(isfinite(R.draws))
        L.reason = ['refit_cell:' strjoin(R.reasons,',')];
    else
        W = row.cells(c);
        L.mean_reweighted = W.estimate(1);
        L.khat_reweighted = W.khat_influence;
        has_numbers = ~isempty(W.draws) && all(isfinite(W.draws));
        if ~W.available
            L.reason = ['cell:' strjoin(W.reasons,',')];
        elseif W.khat_influence < k_bound && R.khat_influence < k_bound
            %positive form: an unavailable k is never below the bound
            L.status = 'gated';
        else
            L.status = 'compared_not_gated';
        end
    end
    if ~isempty(gate_reason)
        %the gate comes first: a fit that did not pass has no compared cell
        L.status = 'not_compared';
        L.reason = strtrim([gate_reason ' ' L.reason]);
    end
    if has_numbers
        z = localStatistics(t,row.cells(c),R,order_base,order_refit);
        L.z_mean = z(1); L.z_lower = z(2); L.z_upper = z(3);
    end
    %the negative control: the same cell without the redraw
    if control.available && numel(control.cells) >= c && ~isempty(R.draws) && ...
            all(isfinite(R.draws)) && ~isempty(control.cells(c).draws) && ...
            all(isfinite(control.cells(c).draws))
        K = control.cells(c);
        L.control_mean = K.estimate(1);
        z = localStatistics(t,K,R,order_base,order_refit);
        L.control_z_mean = z(1); L.control_z_lower = z(2); L.control_z_upper = z(3);
    end
    lines{c} = L;
end
end

function se = localBatchSe(t,x,order)
%Batch-means standard error of the mean of a series given in the stored draw
%order: x(order) is the series in chain order (iterations by chains); each
%chain is cut into equally long consecutive batches, 40 in all, and the
%standard error is the standard deviation of the 40 batch means over the
%root of 40.
xc = x(order);
[niter,nchains] = size(xc);
B = TestGammaDifftrtSensitivityRefit.Batches;
per_chain = B/nchains;
t.assertTrue(per_chain == round(per_chain) && mod(niter,per_chain) == 0, ...
    'The chain grid cannot be cut into 40 equal batches that respect the chains.');
len = niter/per_chain;
means = mean(reshape(xc,len,B),1);      %column-major: batches run within chains
se = std(means)/sqrt(B);
end

function lines = localComparisonLines(name,c)
%Text lines of one record's descriptive comparison (three parameters by three
%statistics of z_paired), or the reason there is none.
if ~isstruct(c) || ~isscalar(c) || ~isfield(c,'available') || ~isequal(c.available,true)
    why = 'no comparison in the record';
    if isstruct(c) && isscalar(c) && isfield(c,'reason'); why = c.reason; end
    lines = {sprintf('   %-18s unavailable (%s)',name,why)};
    return
end
lines = cell(1,3);
for k = 1:3
    lines{k} = sprintf('   %-18s %-9s %7.2f %7.2f %7.2f',name,c.parameters{k},c.z_paired(k,:));
end
end

function m = localMax(z)
%Largest value of an array, NaN when it is empty or holds a NaN (max would
%hide a NaN).
if isempty(z)
    m = NaN;
elseif any(isnan(z(:)))
    m = NaN;
else
    m = max(z(:));
end
end
