classdef TestDiffDynrelTrtReliability < PsyRATTestBase
    % Deterministic unit tests for the group-level trial + occasion two-facet
    % dynamic difference-score reliability calculator (psyrat_rel_diffdynrel_trt,
    % Rast & Clayson, analysis 15) and the summary isdifftrt branch
    % (psyrat_dynrel_summary). No CmdStan: the calculator is checked against the
    % closed-form two-facet gain-minus-loss coefficients (the same forms as
    % psyrat_diffrel_trt, every component a gain-minus-loss contrast variance,
    % with the per-event residual sigma_e,event(z) = exp(b_sigma[event] +
    % b_sigma_dim[event].z)) for all three reltypes, using single-draw inputs so
    % the credible interval collapses to the point estimate. In most tests the
    % events are balanced (obs1=obs2, nocc1=nocc2), so the D-study harmonic means
    % reduce to the per-facet contrast variance divided by the per-facet n'. The
    % tests on G214 give each event a trial count of its own. The live known-truth
    % recovery is a separate slow test (TestDiffDynrelTrtRecovery).

    methods (Test)

        % ---- calculator: all three reltypes vs closed form -------------------

        function testReltype3OneDimMatchesClosedForm(testCase)
            p = localPars();
            z1 = [-2 -1 0 1 2];
            out = localCalc(p, 1, z1, [], 3);
            for a = 1:numel(z1)
                [wp1, wp2] = localResid(p, z1(a), []);
                Gcf = localClosed(3, 'gen', p, wp1, wp2);
                Dcf = localClosed(3, 'dep', p, wp1, wp2);
                testCase.verifyEqual(out.G.pt(a), Gcf, 'AbsTol', 1e-10);
                testCase.verifyEqual(out.D.pt(a), Dcf, 'AbsTol', 1e-10);
            end
            % single-draw inputs: CI bounds collapse to the point estimate
            testCase.verifyEqual(out.G.ll, out.G.pt, 'AbsTol', 1e-12);
            testCase.verifyEqual(out.G.ul, out.G.pt, 'AbsTol', 1e-12);
        end

        function testReltype1And2MatchClosedForm(testCase)
            p = localPars();
            z1 = [-1 0 1];
            for rt = [1 2]
                out = localCalc(p, 1, z1, [], rt);
                for a = 1:numel(z1)
                    [wp1, wp2] = localResid(p, z1(a), []);
                    Gcf = localClosed(rt, 'gen', p, wp1, wp2);
                    Dcf = localClosed(rt, 'dep', p, wp1, wp2);
                    testCase.verifyEqual(out.G.pt(a), Gcf, 'AbsTol', 1e-10);
                    testCase.verifyEqual(out.D.pt(a), Dcf, 'AbsTol', 1e-10);
                end
            end
        end

        function testDependabilityNotAboveGeneralizability(testCase)
            p = localPars();
            for rt = [1 2 3]
                out = localCalc(p, 1, -2:0.5:2, [], rt);
                testCase.verifyLessThanOrEqual(out.D.pt, out.G.pt + 1e-12);
            end
        end

        function testReliabilityDecreasesAsResidualGrows(testCase)
            % positive event-1 and event-2 scale slopes -> residual grows with z
            p = localPars(); p.bg = 0.4; p.bl = 0.4;
            out = localCalc(p, 1, -2:1:2, [], 3);
            testCase.verifyTrue(all(diff(out.G.pt) < 0));
        end

        % ---- occasion n' --------------------------------------------------

        function testMoreOccasionsRaisesReliability(testCase)
            p = localPars();
            out1 = localCalc(p, 1, 0, [], 3);        % nocc default 1
            p2 = p; p2.nocc = 4;
            out4 = localCalc(p2, 1, 0, [], 3);
            testCase.verifyGreaterThan(out4.G.pt, out1.G.pt);
        end

        function testNoccDefaultsToOne(testCase)
            p = localPars();
            ba = localBlockArgs(p);
            out = psyrat_rel_diffdynrel_trt(ba{:}, ...
                'b_sigma', [p.ls1 p.ls2], 'b_sigma_dim', [p.bg p.bl], ...
                'ndim', 1, 'z1', 0, 'obs', p.nt, 'reltype', 3, 'CI', .95);
            testCase.verifyEqual(out.nocc, 1);
        end

        % ---- two dimensions -------------------------------------------------

        function testTwoDimMatchesClosedFormAndShape(testCase)
            p = localPars();
            p.bsd = [0.2 -0.1 0.15 0.05 0.03 -0.02]; % [g_z1 l_z1 g_z2 l_z2 g_z1z2 l_z1z2]
            z1 = [-1 0 1]; z2 = [-1 1];
            out = localCalc(p, 2, z1, z2, 3);
            testCase.verifySize(out.G.pt, [numel(z1) numel(z2)]);
            for a = 1:numel(z1)
                for c = 1:numel(z2)
                    [wp1, wp2] = localResid(p, z1(a), z2(c));
                    Gcf = localClosed(3, 'gen', p, wp1, wp2);
                    testCase.verifyEqual(out.G.pt(a, c), Gcf, 'AbsTol', 1e-10);
                end
            end
        end

        % ---- validation -----------------------------------------------------

        function testRejectsWrongSlopeCount(testCase)
            p = localPars();
            ba = localBlockArgs(p);
            testCase.verifyError(@() psyrat_rel_diffdynrel_trt(ba{:}, ...
                'b_sigma', [p.ls1 p.ls2], 'b_sigma_dim', [1 2 3 4 5 6], ...
                'ndim', 1, 'z1', 0, 'obs', p.nt, 'reltype', 3, 'CI', .95), ...
                'varargin:bsigmadim');
        end

        function testRejectsBadReltype(testCase)
            p = localPars();
            testCase.verifyError(@() localCalc(p, 1, 0, [], 4), 'varargin:reltype');
        end

        % ---- one trial count for each event (G214) --------------------------

        function testAPairOfTrialCountsByHand(testCase)
            % Only persons (difference variance 4) and residuals (variance 25 in
            % each event) differ from zero, one occasion: G = 4/(4 + 25/n1 + 25/n2).
            p = localPars(); none = localBlock(0, 0, 0);
            p.idvc = localBlock(4, 0, 0); p.trvc = none; p.ocvc = none;
            p.tidvc = none; p.oidvc = none; p.tovc = none;
            p.ls1 = log(5); p.ls2 = log(5); p.nocc = 1;
            p.nt = [10 40]; unequal = localCalc(p, 1, 0, [], 3);
            p.nt = [25 25]; equal = localCalc(p, 1, 0, [], 3);
            p.nt = 25;      single = localCalc(p, 1, 0, [], 3);
            testCase.verifyEqual(unequal.G.pt, 4/(4 + 25/10 + 25/40), 'AbsTol', 1e-12);
            testCase.verifyEqual(unequal.obs, [10 40]);
            testCase.verifyEqual(equal.G.pt, 2/3, 'AbsTol', 1e-12);
            testCase.verifyEqual(single.G.pt, equal.G.pt, 'AbsTol', 1e-12);
            testCase.verifyEqual(single.obs, 25);
            % Person by trial variances of 8 and 8 with covariance 4 add, at 10 and
            % 40 trials, 8/10 + 8/40 - 2*4/16 = .5: PsyRAT divides the covariance by
            % the harmonic mean of the two counts, here 16.
            p.nt = [10 40]; p.tidvc = localBlock(8, 8, 4);
            testCase.verifyEqual(localCalc(p, 1, 0, [], 3).G.pt, 4/(4 + .5 + 3.125), 'AbsTol', 1e-12);
        end

        function testAPairMatchesTheClosedForm(testCase)
            % All variance components, all three coefficients, 6 and 14 trials.
            p = localPars(); p.nt = [6 14]; z1 = [-1 0 1];
            for rt = 1:3
                out = localCalc(p, 1, z1, [], rt);
                for a = 1:numel(z1)
                    [wp1, wp2] = localResid(p, z1(a), []);
                    testCase.verifyEqual(out.G.pt(a), ...
                        localClosed(rt, 'gen', p, wp1, wp2), 'AbsTol', 1e-10);
                    testCase.verifyEqual(out.D.pt(a), ...
                        localClosed(rt, 'dep', p, wp1, wp2), 'AbsTol', 1e-10);
                end
            end
        end

        function testRefusesOtherTrialCounts(testCase)
            p = localPars();
            for bad = {[10 20 30], [10 0], [10 NaN], 0, []}
                p.nt = bad{1};
                testCase.verifyError(@() localCalc(p, 1, 0, [], 3), 'varargin:obs');
            end
            % With a residual correlation the events are paired trial by trial.
            ba = localBlockArgs(p);
            paired = @(obs) psyrat_rel_diffdynrel_trt(ba{:}, ...
                'b_sigma', [p.ls1 p.ls2], 'b_sigma_dim', [p.bg p.bl], 'ndim', 1, ...
                'z1', 0, 'obs', obs, 'reltype', 3, 'CI', .95, 'rescor', .3);
            testCase.verifyError(@() paired([10 20]), 'varargin:obsrescor');
            testCase.verifyError(@() paired([10 10]), 'varargin:obsrescor');
            testCase.verifyEqual(paired(10).obs, 10);
        end

        function testSummaryUsesTheStoredPair(testCase)
            % Analysis 15 by default, with a count typed by the user, and with a
            % typed pair. The typed single count applies to both events.
            p = localPars(); REL = localFabricateRel(p, 1);
            REL.out.ntrials = 10; REL.out.ntrials_ev = [6; 14];
            testCase.verifySurface(REL, {}, p, [6 14], [6 14], 10);
            testCase.verifySurface(REL, {'obs', 9}, p, [9 9], [], 9);
            testCase.verifySurface(REL, {'obs', [20 5]}, p, [20 5], [20 5], 13);
        end

        function testAResultWithoutThePairSaysSo(testCase)
            % A fit saved before this change keeps its numbers and shows a notice.
            p = localPars(); p.nocc = 1; REL = localFabricateRel(p, 1);
            S = testCase.verifyWarning(@() psyrat_dynrel_summary(REL, ...
                'reltype', 3), 'dynrel:noPerEventCounts');
            testCase.verifyEmpty(S.strata.obs_ev);
            testCase.verifyEqual(S.strata.obs, p.nt);
            testCase.verifyWarningFree(@() psyrat_dynrel_summary(REL, ...
                'reltype', 3, 'obs', 8));
        end

        function testTheFigureNamesBothCountsAndTheVisits(testCase)
            p = localPars(); REL = localFabricateRel(p, 1);
            REL.out.ntrials_ev = [6; 14];
            S = psyrat_dynrel_summary(REL, 'reltype', 3, 'nocc', 2);
            f = psyrat_dynrelplot(S);
            testCase.addTeardown(@() close(f(isvalid(f))));
            shown = findall(f, '-property', 'String');
            text = strjoin(string(arrayfun(@(h) strjoin(string(h.String)), shown, ...
                'UniformOutput', false)));
            testCase.verifySubstring(char(text), 'n''=6/14, occ=2');
        end

        function testTheEngineStoresThePair(testCase)
            % Source pin on wiring that only a fit reaches: analyses 15 and 16
            % take the pair for the Gaussian family from the function that serves
            % analyses 12 and 13, with one count per participant and visit.
            file = fullfile(testCase.projectRoot(), 'subroutines', 'estimation', ...
                'psyrat_computevarcomp.m');
            code = regexprep(fileread(file), '%[^\n]*', '');
            for c = [15 16]
                block = extractBetween(code, sprintf('\n    case %d ', c), ...
                    sprintf('\n    case %d ', c + 1));
                testCase.assertNumElements(block, 1);
                testCase.verifyEqual(count(block{1}, ...
                    'nev_group = psyrat_diff_event_counts(darray.data{i}.oid2'), 1);
                testCase.verifyEqual(count(block{1}, ...
                    'REL.out.ntrials_ev(:,end+1) = nev_group;'), 1);
            end
        end

        % ---- summary isdifftrt branch (end to end, fabricated REL) ----------

        function testSummaryTrtDiffSurfaceMatchesClosedForm(testCase)
            p = localPars();
            REL = localFabricateRel(p, 1);
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'reltype', 3, 'nocc', []);
            st = summ.strata(1);
            testCase.verifyEqual(st.obs, p.nt);   % per-event per-cell median
            testCase.verifyEqual(st.nocc, 1);     % owner default
            for a = 1:numel(st.z1)
                [wp1, wp2] = localResid(p, st.z1(a), []);
                pn = p; pn.nocc = 1;
                Gcf = localClosed(3, 'gen', pn, wp1, wp2);
                testCase.verifyEqual(st.G.pt(a), Gcf, 'AbsTol', 1e-8);
            end
        end

        function testSummaryObservedOccasions(testCase)
            p = localPars();
            REL = localFabricateRel(p, 1);
            REL.out.nocc(1) = 5;
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'reltype', 3, ...
                'nocc', 'observed');
            testCase.verifyEqual(summ.strata(1).nocc, 5);
        end

        function testSummaryVarcompTable(testCase)
            p = localPars();
            REL = localFabricateRel(p, 1);
            summ = psyrat_dynrel_summary(REL, 'CI', .95, 'reltype', 3);
            vc = summ.strata(1).varcomp;
            % the difference universe-score contrast variance must be present and
            % equal the hand value
            testCase.verifyTrue(any(strcmp(vc.symbol, 'sigma^2_p_delta')));
            uni = localDelta(p.idvc);
            testCase.verifyEqual(vc.estimate(strcmp(vc.symbol,'sigma^2_p_delta')), ...
                uni, 'AbsTol', 1e-8);
            % occasion difference variance row exists (two-facet specific)
            testCase.verifyTrue(any(strcmp(vc.symbol, 'sigma^2_o_delta')));
        end

    end

    methods
        function verifySurface(testCase, REL, options, p, counts, pair, single)
            % The surface at the given counts, and the counts the summary reports.
            S = psyrat_dynrel_summary(REL, 'reltype', 3, 'ngrid', 5, options{:});
            st = S.strata; p.nt = counts; p.nocc = 1;
            testCase.verifyEqual(st.obs_ev, pair);
            testCase.verifyEqual(st.obs, single);
            for a = 1:numel(st.z1)
                [wp1, wp2] = localResid(p, st.z1(a), []);
                testCase.verifyEqual(st.G.pt(a), ...
                    localClosed(3, 'gen', p, wp1, wp2), 'AbsTol', 1e-10);
                testCase.verifyEqual(st.D.pt(a), ...
                    localClosed(3, 'dep', p, wp1, wp2), 'AbsTol', 1e-10);
            end
        end
    end
end

% ---- helpers ------------------------------------------------------------------

function p = localPars()
% Single-draw event 2x2 covariance blocks + per-event residual log-SDs + design.
p.idvc  = localBlock(9, 7, 2);     % person (-> bp)
p.trvc  = localBlock(1.5, 1.0, 0.3); % trial (-> bt)
p.ocvc  = localBlock(1.2, 0.9, 0.2); % occasion (-> bo)
p.tidvc = localBlock(1.0, 0.8, 0.25);% person x trial (-> bpi)
p.oidvc = localBlock(0.9, 0.7, 0.2); % person x occasion (-> bpo)
p.tovc  = localBlock(0.5, 0.4, 0.1); % trial x occasion (-> boi)
p.ls1 = log(3); p.ls2 = log(2.5);   % per-event residual log-SD at z = 0
p.bg = 0.2; p.bl = -0.1;            % event-specific scale slopes (one dimension)
p.bsd = [];                        % two-dimension slope row (set in 2-dim test)
p.nt = 8; p.nocc = 2;              % per-event trial / occasion n'
end

function M = localBlock(v11, v22, c12)
M = zeros(1,2,2); M(1,1,1) = v11; M(1,2,2) = v22; M(1,1,2) = c12; M(1,2,1) = c12;
end

function d = localDelta(M)
% gain-minus-loss contrast variance from a single-draw 2x2 block
d = M(1,1,1) + M(1,2,2) - 2*M(1,2,1);
end

function [wp1, wp2] = localResid(p, z1, z2)
% per-event residual VARIANCE at (z1[,z2]) (exp of the log-SD, squared)
if isempty(p.bsd)
    er1 = p.ls1 + p.bg*z1;
    er2 = p.ls2 + p.bl*z1;
else
    zt = [z1; z2; z1*z2];
    er1 = p.ls1 + [p.bsd(1) p.bsd(3) p.bsd(5)] * zt;
    er2 = p.ls2 + [p.bsd(2) p.bsd(4) p.bsd(6)] * zt;
end
wp1 = exp(er1)^2; wp2 = exp(er2)^2;
end

function args = localBlockArgs(p)
args = {'id_varcov', p.idvc, 'trl_varcov', p.trvc, 'occ_varcov', p.ocvc, ...
    'tid_varcov', p.tidvc, 'oid_varcov', p.oidvc, 'to_varcov', p.tovc};
end

function out = localCalc(p, ndim, z1, z2, reltype)
if isempty(p.bsd)
    bsd = [p.bg p.bl];
else
    bsd = p.bsd;
end
args = [localBlockArgs(p), {'b_sigma', [p.ls1 p.ls2], 'b_sigma_dim', bsd, ...
    'ndim', ndim, 'z1', z1, 'obs', p.nt, 'nocc', p.nocc, 'reltype', reltype, ...
    'CI', .95}];
if ~isempty(z2); args = [args, {'z2', z2}]; end
out = psyrat_rel_diffdynrel_trt(args{:});
end

function rel = localClosed(reltype, est, p, wp1, wp2)
% Closed-form two-facet gain-minus-loss coefficient, mirroring psyrat_diffrel_trt.
% Each block is divided event by event; its covariance by the harmonic mean of the
% two trial counts. With one count this is the contrast variance / n'.
nt = p.nt; if isscalar(nt); nt = [nt nt]; end
no = p.nocc; hm = 2/(1/nt(1) + 1/nt(2));
over = @(M) M(1,1,1)/nt(1) + M(1,2,2)/nt(2) - 2*M(1,2,1)/hm;
bp  = localDelta(p.idvc);
bpi = over(p.tidvc);                 % person x trial
bpo = localDelta(p.oidvc)/no;        % person x occasion
bt  = over(p.trvc);                  % trial
bo  = localDelta(p.ocvc)/no;         % occasion
boi = over(p.tovc)/no;               % trial x occasion
res = (wp1/nt(1) + wp2/nt(2))/no;    % residual (er_cov = 0)
switch reltype
    case 1 % equivalence (occasion fixed)
        uni = bp + bpo; rel_err = bpi + res; abs_err = rel_err + bt + boi;
    case 2 % stability (trial fixed)
        uni = bp + bpi; rel_err = bpo + res; abs_err = rel_err + bo + boi;
    case 3 % equivalence and stability (both random)
        uni = bp; rel_err = bpi + bpo + res; abs_err = rel_err + bt + bo + boi;
end
switch est
    case 'gen'; rel = uni / (uni + rel_err);
    case 'dep'; rel = uni / (uni + abs_err);
end
end

function REL = localFabricateRel(p, ndim)
% Fabricate a one-stratum ic_diff_dynrel_trt REL with single-draw (constant)
% posterior values matching the case-15 storage layout.
REL = struct();
REL.analysis = 'ic_diff_dynrel_trt';
REL.ndim = ndim;
if ndim == 1
    REL.dim_names = {'dim1'};
    bsd = [p.bg p.bl]; bdim = [1 0.5];
else
    REL.dim_names = {'dim1', 'dim2'};
    bsd = [p.bg p.bl 0.1 0.05 0 0]; bdim = [1 0.5 0.3 0.2 0 0];
end
REL.out = struct();
REL.out.labels = {'none'};
REL.out.dimz = {(-1.5:1:1.5)'};
REL.out.ntrials = p.nt;
REL.out.nocc = p.nocc;
REL.out.id_varcov  = {num2cell(p.idvc)};
REL.out.trl_varcov = {num2cell(p.trvc)};
REL.out.occ_varcov = {num2cell(p.ocvc)};
REL.out.tid_varcov = {num2cell(p.tidvc)};
REL.out.oid_varcov = {num2cell(p.oidvc)};
REL.out.to_varcov  = {num2cell(p.tovc)};
REL.out.b_sigma = {num2cell([p.ls1 p.ls2])};
REL.out.b_sigma_dim = {num2cell(bsd)};
REL.out.b_dim = {num2cell(bdim)};
end
