classdef TestG148PerEventNprime < PsyRATTestBase
    % G148 and G159: per-event n' for the NON-CONCURRENT dynamic difference
    % designs (analysis 12, ic_diff_dynrel, and analysis 13,
    % ic_diff_dynrel_sserrvar).
    %
    % WHAT IS UNDER TEST. Before this change the Gaussian arms of analyses 12
    % and 13 evaluated the typical-person surface at ONE scalar n' for both
    % events (the median total row count divided by two), and the engine
    % stored per-event counts only for the gamma arm of case 12. A two-event
    % difference design is routinely unbalanced (for example error versus
    % correct trials), and the scalar is the per-event count of neither event
    % in that case. The change: the engine stores REL.out.ntrials_ev for
    % cases 12 and 13 in both families, psyrat_rel_diffdynrel accepts a
    % per-event pair, and psyrat_dynrel_summary passes the stored pair to it.
    %
    % No CmdStan. The calculator and the summary are driven with fabricated
    % constant-draw results and checked against the closed form
    %   uni    = bp1 + bp2 - 2*bp_cov
    %   relerr = wp1/n1 + wp2/n2
    %   abserr = relerr + bt1/n1 + bt2/n2 - 2*bt_cov/harm(n1,n2)
    %   G = uni/(uni + relerr),  D = uni/(uni + abserr)
    % which is the psyrat_diffrel formula the surface reuses. The harmonic-mean
    % scaler on the trial covariance is the shipped convention (ledger S13 and
    % RC-01 discuss it); this file pins that the per-event pair REACHES that
    % formula, and takes no position on the scaler.
    %
    % SCOPE. These tests show the wiring and the arithmetic. They do not show
    % that a live fit recovers planted components from unbalanced data; that
    % needs the CmdStan recovery runs recorded against G148.

    methods (Test)

        % --- calculator: psyrat_rel_diffdynrel ---------------------------

        function testCalculatorPerEventPairMatchesClosedForm(testCase)
            [idvc, trvc, uni] = localVarcov();
            ls = [log(3) log(2.5)]; sl = [0.2 -0.1]; n = [12 30];
            z1 = [-2 -1 0 1 2];
            out = psyrat_rel_diffdynrel('id_varcov', idvc, 'trl_varcov', trvc, ...
                'b_sigma', ls, 'b_sigma_dim', sl, 'ndim', 1, 'z1', z1, ...
                'obs', n, 'CI', .95);
            [Gcf, Dcf] = localClosedForm(uni, trvc, ls, sl, z1, n);
            testCase.verifyEqual(out.G.pt, Gcf, 'AbsTol', 1e-10);
            testCase.verifyEqual(out.D.pt, Dcf, 'AbsTol', 1e-10);
            testCase.verifyEqual(out.obs, n, ...
                'out.obs must report the per-event pair the surface used.');
        end

        function testCalculatorScalarStillBroadcasts(testCase)
            % A scalar obs keeps its meaning: the same count for both events.
            [idvc, trvc] = localVarcov();
            common = {'id_varcov', idvc, 'trl_varcov', trvc, ...
                'b_sigma', [log(3) log(2.5)], 'b_sigma_dim', [0.2 -0.1], ...
                'ndim', 1, 'z1', -1:1, 'CI', .95};
            a = psyrat_rel_diffdynrel(common{:}, 'obs', 20);
            b = psyrat_rel_diffdynrel(common{:}, 'obs', [20 20]);
            testCase.verifyEqual(a.G.pt, b.G.pt, 'AbsTol', 1e-12);
            testCase.verifyEqual(a.D.pt, b.D.pt, 'AbsTol', 1e-12);
            testCase.verifyEqual(a.obs, 20, ...
                'A scalar obs must be reported back as the scalar given.');
        end

        function testCalculatorUnequalPairMovesTheSurface(testCase)
            % Non-vacuity: [12 30] and the scalar 21 (their mean) must give
            % different coefficients, otherwise the pair is not being used.
            [idvc, trvc] = localVarcov();
            common = {'id_varcov', idvc, 'trl_varcov', trvc, ...
                'b_sigma', [log(3) log(2.5)], 'b_sigma_dim', [0.2 -0.1], ...
                'ndim', 1, 'z1', 0, 'CI', .95};
            a = psyrat_rel_diffdynrel(common{:}, 'obs', [12 30]);
            b = psyrat_rel_diffdynrel(common{:}, 'obs', 21);
            testCase.verifyGreaterThan(abs(a.G.pt - b.G.pt), 1e-4);
        end

        function testCalculatorRejectsBadObs(testCase)
            [idvc, trvc] = localVarcov();
            common = {'id_varcov', idvc, 'trl_varcov', trvc, ...
                'b_sigma', [log(3) log(2.5)], 'b_sigma_dim', [0.2 -0.1], ...
                'ndim', 1, 'z1', 0, 'CI', .95};
            % three counts for a two-event design
            testCase.verifyError(@() psyrat_rel_diffdynrel(common{:}, ...
                'obs', [10 20 30]), 'varargin:obs');
            % a count below 1 in either slot
            testCase.verifyError(@() psyrat_rel_diffdynrel(common{:}, ...
                'obs', [10 0]), 'varargin:obs');
            % a non-finite count
            testCase.verifyError(@() psyrat_rel_diffdynrel(common{:}, ...
                'obs', [10 NaN]), 'varargin:obs');
        end

        function testCalculatorRefusesPairWithResidualCorrelation(testCase)
            % The concurrent variants supply rescor. Their events are paired
            % trial by trial, so one count applies to both. A pair is refused
            % by name, equal or not (as every non-scalar was before G148), so
            % obs and out.obs stay scalar on the concurrent path.
            [idvc, trvc] = localVarcov();
            common = {'id_varcov', idvc, 'trl_varcov', trvc, ...
                'b_sigma', [log(3) log(2.5)], 'b_sigma_dim', [0.2 -0.1], ...
                'ndim', 1, 'z1', 0, 'CI', .95, 'rescor', 0.3};
            testCase.verifyError(@() psyrat_rel_diffdynrel(common{:}, ...
                'obs', [12 30]), 'varargin:obsrescor');
            testCase.verifyError(@() psyrat_rel_diffdynrel(common{:}, ...
                'obs', [20 20]), 'varargin:obsrescor');
            a = psyrat_rel_diffdynrel(common{:}, 'obs', 20);
            testCase.verifyEqual(a.obs, 20);
        end

        % --- summary: psyrat_dynrel_summary ------------------------------

        function testSummaryGaussian12UsesStoredPerEventCounts(testCase)
            REL = localFakeDiffREL();
            REL.out.ntrials_ev = [12; 30];
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'ngrid', 7);
            st = summ.strata(1);
            testCase.verifyEqual(st.obs_ev, [12 30]);
            testCase.verifyEqual(st.obs, 21, ...
                'The scalar reference count is the rounded mean of the pair.');
            [~, trvc, uni] = localVarcov();
            [Gcf, Dcf] = localClosedForm(uni, trvc, [log(3) log(2.5)], ...
                [0.2 -0.1], st.z1, [12 30]);
            testCase.verifyEqual(st.G.pt(:)', Gcf, 'AbsTol', 1e-10);
            testCase.verifyEqual(st.D.pt(:)', Dcf, 'AbsTol', 1e-10);
        end

        function testSummaryGaussian13UsesStoredPerEventCounts(testCase)
            REL = localFakeSubjREL();
            REL.out.ntrials_ev = [12; 30];
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'ngrid', 7);
            st = summ.strata(1);
            testCase.verifyEqual(st.obs_ev, [12 30]);
            [~, trvc, uni] = localVarcov();
            [Gcf, Dcf] = localClosedForm(uni, trvc, [log(3) log(2.5)], ...
                [0.2 -0.1], st.z1, [12 30]);
            testCase.verifyEqual(st.G.pt(:)', Gcf, 'AbsTol', 1e-10);
            testCase.verifyEqual(st.D.pt(:)', Dcf, 'AbsTol', 1e-10);

            % The per-participant table uses each participant's own counts
            % (ssinfo.trls1 / trls2) and must not move with the reference pair.
            base = psyrat_dynrel_summary(localFakeSubjREL(), 'CI', .95, 'ngrid', 7);
            testCase.verifyEqual(st.ssrel_table.gen_pt, ...
                base.strata(1).ssrel_table.gen_pt, 'AbsTol', 1e-12);
            testCase.verifyEqual(st.ssrel_table.dep_pt, ...
                base.strata(1).ssrel_table.dep_pt, 'AbsTol', 1e-12);
        end

        function testSummaryWithoutStoredCountsKeepsScalarSurface(testCase)
            % A result saved before the engine stored per-event counts has no
            % ntrials_ev. Its numbers and its summary layout must not change:
            % the scalar count is used for both events and obs_ev stays empty
            % (so report and export tables keep their columns).
            REL = localFakeDiffREL();
            ws = warning('off', 'dynrel:noPerEventCounts');
            restore = onCleanup(@() warning(ws));
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'ngrid', 7);
            st = summ.strata(1);
            testCase.verifyEmpty(st.obs_ev);
            testCase.verifyEqual(st.obs, 20);
            [~, trvc, uni] = localVarcov();
            [Gcf, Dcf] = localClosedForm(uni, trvc, [log(3) log(2.5)], ...
                [0.2 -0.1], st.z1, [20 20]);
            testCase.verifyEqual(st.G.pt(:)', Gcf, 'AbsTol', 1e-10);
            testCase.verifyEqual(st.D.pt(:)', Dcf, 'AbsTol', 1e-10);
        end

        function testSummaryWithoutStoredCountsSaysSo(testCase)
            % The balanced assumption is stated once per call, by identifier,
            % because the counts cannot be recovered from a stored result.
            REL = localFakeDiffREL();
            testCase.verifyWarning(@() psyrat_dynrel_summary(REL, 'CI', .95, ...
                'ngrid', 5), 'dynrel:noPerEventCounts');
            % no notice when the counts are stored, or when the caller chose n'
            REL2 = localFakeDiffREL(); REL2.out.ntrials_ev = [20; 20];
            testCase.verifyWarningFree(@() psyrat_dynrel_summary(REL2, ...
                'CI', .95, 'ngrid', 5));
            testCase.verifyWarningFree(@() psyrat_dynrel_summary(REL, ...
                'CI', .95, 'ngrid', 5, 'obs', 20));
        end

        function testSummaryAcceptsPerEventOverride(testCase)
            % A caller-supplied pair wins over the stored counts; a scalar
            % override is the same count for both events and leaves obs_ev
            % empty, as before.
            REL = localFakeDiffREL();
            REL.out.ntrials_ev = [12; 30];
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'ngrid', 5, ...
                'obs', [10 40]);
            st = summ.strata(1);
            testCase.verifyEqual(st.obs_ev, [10 40]);
            [~, trvc, uni] = localVarcov();
            Gcf = localClosedForm(uni, trvc, [log(3) log(2.5)], [0.2 -0.1], ...
                st.z1, [10 40]);
            testCase.verifyEqual(st.G.pt(:)', Gcf, 'AbsTol', 1e-10);

            sc = psyrat_dynrel_summary(REL, 'CI', .95, 'ngrid', 5, 'obs', 25);
            testCase.verifyEmpty(sc.strata(1).obs_ev);
            testCase.verifyEqual(sc.strata(1).obs, 25);
        end

        % --- engine: per-event counts ------------------------------------

        function testEventCountsAreMediansOverContributors(testCase)
            % 3 participants. Event 1 rows: 4, 6, 8 (median 6). Event 2 rows:
            % 10, 20, 0. Participant 3 has no event-2 rows and must not pull
            % the median toward zero: median(10, 20) = 15.
            id2 = [repmat(1,4,1); repmat(2,6,1); repmat(3,8,1); ...
                repmat(1,10,1); repmat(2,20,1)]; %#ok<REPMAT>
            m1 = [true(18,1); false(30,1)];
            m2 = ~m1;
            nev = psyrat_diff_event_counts(id2, {m1, m2}, 'g', {'e1','e2'});
            testCase.verifyEqual(nev, [6; 15]);
        end

        function testEventCountsRefuseAnEventWithNoRows(testCase)
            id2 = [1;1;2;2];
            m1 = true(4,1); m2 = false(4,1);
            testCase.verifyError(@() psyrat_diff_event_counts(id2, {m1, m2}, ...
                'grp', {'e1','e2'}), 'varargin:diffeventrows');
        end

        function testEngineStoresCountsInCases12And13(testCase)
            % Source pin on wiring that only a live fit executes. Each of the
            % two cases must append REL.out.ntrials_ev exactly once, from the
            % shared helper, and outside any family guard (the Gaussian arms
            % were the ones left on the scalar). TestRelOutFieldInit checks,
            % separately and for every branch, that the slot is initialized.
            file = fullfile(testCase.projectRoot(), 'subroutines', ...
                'estimation', 'psyrat_computevarcomp.m');
            raw = regexp(fileread(file), '\r\n|\n|\r', 'split');
            caseStart = find(~cellfun(@isempty, regexp(raw, ...
                '^    case (\d+|\{[^}]*\})', 'once')));
            for c = [12 13]
                first = find(~cellfun(@isempty, regexp(raw, ...
                    sprintf('^    case %d\\s', c), 'once')), 1);
                testCase.assertNotEmpty(first, ...
                    sprintf('case %d not found; the pin would pass vacuously.', c));
                last = min([caseStart(caseStart > first) - 1, numel(raw)]);
                block = raw(first:last);
                code = regexprep(block, '%.*$', '');
                grow = find(contains(code, 'REL.out.ntrials_ev(:,end+1)'));
                testCase.verifyNumElements(grow, 1, sprintf( ...
                    'case %d must append ntrials_ev exactly once.', c));
                testCase.verifyTrue(any(contains(code, ...
                    'psyrat_diff_event_counts(')), sprintf( ...
                    'case %d must take its counts from the shared helper.', c));
                % The append must sit at the same nesting depth as the append
                % of the scalar count, REL.out.ntrials, which every family
                % reaches. A deeper indent means a guard was opened around it
                % (the pre-G148 state: `if strcmp(REL.family,'gamma')`).
                sib = find(~cellfun(@isempty, regexp(code, ...
                    'REL\.out\.ntrials\(:,end\+1\)', 'once')), 1);
                testCase.assertNotEmpty(sib, sprintf( ...
                    'case %d: scalar ntrials append not found.', c));
                if isscalar(grow)
                    indent = @(s) numel(s) - numel(strtrim(s)) ...
                        - (numel(s) - numel(deblank(s)));
                    testCase.verifyEqual(indent(code{grow}), indent(code{sib}), ...
                        sprintf(['case %d appends ntrials_ev at a different ' ...
                        'nesting depth from ntrials (a guard around it?).'], c));
                end
                % the counts are computed once per group, before the fit
                testCase.verifyNumElements(find(contains(code, ...
                    'nev_group = psyrat_diff_event_counts(')), 1);
            end
        end

    end
end

% --- fixtures -----------------------------------------------------------------

function [idvc, trvc, uni] = localVarcov()
% Single-draw person and trial event variance-covariances (location).
idvc = zeros(1,2,2); idvc(1,1,1) = 9; idvc(1,2,2) = 7; idvc(1,2,1) = 2; idvc(1,1,2) = 2;
trvc = zeros(1,2,2); trvc(1,1,1) = 1.5; trvc(1,2,2) = 1.0; trvc(1,2,1) = 0.3; trvc(1,1,2) = 0.3;
uni = idvc(1,1,1) + idvc(1,2,2) - 2*idvc(1,2,1); % = 12
end

function [G, D] = localClosedForm(uni, trvc, ls, sl, z1, n)
% Closed-form difference coefficients at each z, for per-event counts n = [n1 n2].
% ls = per-event log residual SD at z = 0; sl = per-event scale slope.
bt1 = trvc(1,1,1); bt2 = trvc(1,2,2); btc = trvc(1,2,1);
harm = 2 / (1/n(1) + 1/n(2));
G = zeros(1, numel(z1)); D = G;
for a = 1:numel(z1)
    wp1 = exp(ls(1) + sl(1)*z1(a))^2;
    wp2 = exp(ls(2) + sl(2)*z1(a))^2;
    relerr = wp1/n(1) + wp2/n(2);
    abserr = relerr + bt1/n(1) + bt2/n(2) - 2*btc/harm;
    G(a) = uni / (uni + relerr);
    D(a) = uni / (uni + abserr);
end
end

function REL = localFakeDiffREL()
% Minimal Gaussian ic_diff_dynrel (analysis 12) result with constant draws.
% No ntrials_ev: this is the layout of a result saved before G148.
nd = 30;
REL.analysis = 'ic_diff_dynrel'; REL.ndim = 1; REL.dim_names = {'dim1'};
[idvc1, trvc1] = localVarcov();
o = struct();
o.id_varcov   = {num2cell(repmat(idvc1, nd, 1))};
o.trl_varcov  = {num2cell(repmat(trvc1, nd, 1))};
o.b_sigma     = {num2cell(repmat([log(3) log(2.5)], nd, 1))};
o.b_sigma_dim = {num2cell(repmat([0.2 -0.1], nd, 1))};
o.b_dim       = {num2cell(repmat([1 0.5], nd, 1))};
o.dimz        = {linspace(-1.5, 1.5, 20)'};
o.ntrials     = 20;
o.labels      = {'none'};
REL.out = o;
end

function REL = localFakeSubjREL()
% Minimal Gaussian ic_diff_dynrel_sserrvar (analysis 13) result: the case-12
% layout plus the joint person block and the per-participant slots.
REL = localFakeDiffREL();
REL.analysis = 'ic_diff_dynrel_sserrvar';
nd = 30; nsub = 3;
z = [-1; 0; 1];
REL.out.er_var_ss1 = {num2cell(repmat([log(3) log(3.2) log(2.8)], nd, 1))};
REL.out.er_var_ss2 = {num2cell(repmat([log(2.5) log(2.6) log(2.4)], nd, 1))};
REL.out.sd_id = {num2cell(repmat([2.5 2.0 0.4 0.3], nd, 1))};
Lid = zeros(nd, 4, 4);
for k = 1:nd
    Lid(k, :, :) = eye(4);
end
REL.out.L_id = {num2cell(Lid)};
id = (101:100+nsub)';
trls1 = [20; 18; 22]; trls2 = [20; 16; 24];
REL.out.ssinfo = {table(id, (1:nsub)', z, trls1, trls2, ...
    round((trls1 + trls2)/2), ...
    'VariableNames', {'id','id2','z1','trls1','trls2','trls'})};
REL.out.dimz = {z};
end
