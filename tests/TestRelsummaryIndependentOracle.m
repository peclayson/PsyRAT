classdef TestRelsummaryIndependentOracle < PsyRATTestBase
    %TestRelsummaryIndependentOracle  Check the coefficients that psyrat_relsummary
    %                                 PUBLISHES against the paper-sourced oracle.
    %
    %WHAT THIS CLASS ESTABLISHES
    %   PsyRATIndependentOracle (tests/helpers) is a transcription of Rocha et al.
    %   (2026), Tables 2 and 3, written without reading the production code.
    %   TestIndependentOracleAgreement applies it to the formula kernels
    %   (psyrat_rel_sing, psyrat_rel_trt) one call at a time. That cannot see the layer
    %   above the kernels: psyrat_relsummary, the orchestrator, decides WHICH posterior
    %   draws go into WHICH kernel argument, at WHICH number of trials, and copies the
    %   result into the published struct. A swapped pair of components, a dropped trial
    %   term, or a coefficient evaluated at the wrong n would pass every kernel test.
    %
    %   This class narrows that gap for the two plainest keys:
    %     'sing'  one-facet (persons x trials), both coefficient types
    %             gcoeff = 1  dependability     (absolute error, Rocha Table 2 "D")
    %             gcoeff = 2  generalizability  (relative error, Rocha Table 2 "G")
    %     'trt'   test-retest two-facet design, all three coefficient types
    %             (reltype 1 = CE, 2 = CS, 3 = CES; Rocha Table 3) by both gcoeff.
    %   For each, it calls psyrat_relsummary on FABRICATED posterior draws, then
    %   recomputes every published coefficient from the SAME draws with the oracle
    %   and compares.
    %
    %WHAT THIS CLASS DOES NOT ESTABLISH
    %   * It checks wiring against a transcription of published formulas on
    %     fabricated draws. It is not a recovery study and says nothing about whether
    %     estimation (CmdStan) recovers the variance components.
    %   * Only the no-group, no-event layout (relsummary "analysis 1") is exercised.
    %     The group and event loops (analyses 2 to 4) repeat the wiring at other call
    %     sites, which this class does not reach.
    %   * The difference-score key 'sing_diff' is not covered here (see the note at
    %     the end of the methods block).
    %   * The oracle is the authority for expected values. Nothing here is computed
    %     with a production kernel or with PsyRATAccuracyOracle (the regression
    %     mirror). The only production behavior this file reproduces is HOW draws are
    %     summarized (posterior mean, and quantiles at the credible-interval edges)
    %     and HOW the design point is chosen (the first trial count whose summary
    %     reaches the cutoff; the mean trial count of the retained participants,
    %     and for 'trt' the mean over every participant-by-occasion cell of the
    %     participants whose every occasion reaches the cutoff). Those rules are
    %     REPRODUCED FROM THE PRODUCTION CODE, not from the paper, so the trial
    %     cutoff and the design point are checked for agreement with production
    %     behavior only. What is independently checked is the coefficient at each
    %     of those points.
    %   * Not exercised: a cutoff that is never reached or lies beyond the observed
    %     counts, the median design point, 'meascutoff' 1 and 3, an explicit
    %     'nocc', the SEM and the cut-score fields.
    %
    %IF A TEST HERE FAILS
    %   Do not edit the oracle, and do not loosen the tolerance. A disagreement is a
    %   finding to adjudicate: a deliberate estimand choice, a transcription error in
    %   the oracle, or a defect in the orchestrator's wiring.
    %
    %CONVENTIONS
    %   Production takes STANDARD DEVIATIONS and squares them internally. The oracle
    %   takes VARIANCES. Every oracle call below squares the draws explicitly.
    %
    %TOLERANCE (TOL = 1e-10, absolute)
    %   Both sides evaluate the same closed form on the same draws, so per-draw values
    %   agree to a few units in the last place (about 1e-15 for a coefficient in
    %   (0, 1)). Production reaches the one-facet residual by a different route
    %   (it forms a total SD sqrt(sd_e^2 + sd_i^2), squares it, and subtracts sd_i^2),
    %   which adds rounding of the same order. The published point estimate is the
    %   mean of the per-draw coefficients, and the published limits are quantiles of
    %   them; a mean and a linearly interpolated quantile both move by no more than
    %   the largest per-draw difference. So agreement should sit near 1e-15, and
    %   1e-10 leaves five orders of magnitude of headroom for rounding. The test
    %   fixtureIsSensitiveToWiringErrors checks, with the oracle alone and at one
    %   representative trial count, that each wiring error it lists moves a
    %   coefficient by more than 1e-3; it does not check that margin at every
    %   trial count the other tests publish.

    properties (Constant)
        TOL = 1e-10        %absolute tolerance; see the class header for the reasoning
        NDRAW = 400        %number of fabricated posterior draws
        SEED = 12345       %fixed seed for the fabricated draws (project default)
        CI = 0.90          %credible-interval width passed to psyrat_relsummary.
                           %Deliberately NOT the function's default of .95, so a
                           %call site that ignored the requested width would fail.
        SING_CUTOFF = 0.62 %dependability/generalizability threshold for 'sing'
        TRT_CUTOFF = 0.45  %reliability threshold for 'trt' at n'_o = 1
        TRT_CUTOFF_K2 = 0.60 %reliability threshold for 'trt' at n'_o = 2
        MIN_EFFECT = 1e-3  %smallest move a targeted wiring error must produce
    end

    properties (TestParameter)
        %The three test-retest coefficient types, named as in Rocha Table 3.
        trtReltype = struct('CE', 1, 'CS', 2, 'CES', 3)
        %The two coefficient types: 1 = dependability, 2 = generalizability.
        trtGcoeff = struct('dependability', 1, 'generalizability', 2)
    end

    methods (Test)

        %% ======================================================== 'sing', gcoeff 1
        function singDependabilityMatchesOracle(tc)
            %Dependability (absolute error): the trial main effect sigma2_i must be
            %in the error term, divided by the same n' as the residual.
            localCheckSing(tc, 1);
        end

        %% ======================================================== 'sing', gcoeff 2
        function singGeneralizabilityMatchesOracle(tc)
            %Generalizability (relative error): sigma2_i must be ABSENT. With a
            %nonzero trial component this is a different number from dependability,
            %which is what the existing fixture with a trial SD of 0 could not test.
            localCheckSing(tc, 2);
        end

        %% ======================================================== 'trt'
        function trtMatchesOracle(tc, trtReltype, trtGcoeff)
            %Test-retest at the toolbox's default occasion estimand n'_o = 1.
            localCheckTrt(tc, trtReltype, trtGcoeff, 1);
        end

        function trtTwoOccasionCompositeMatchesOracle(tc, trtReltype, trtGcoeff)
            %Test-retest with 'noccmode', 2: the coefficients are evaluated for a
            %composite over the two observed occasions (n'_o = 2), while the ICC
            %stays the single-observation row. At the default n'_o = 1 a call site
            %that passed a literal 1 instead of the resolved occasion count would
            %agree with the oracle; this case is what tells the two apart.
            localCheckTrt(tc, trtReltype, trtGcoeff, 2);
        end

        %% ======================================================== fixture guard
        function fixtureIsSensitiveToWiringErrors(tc)
            %Guard against a test that cannot fail. If the fabricated components were
            %too similar, or the trial term too small, a swapped or dropped argument
            %would leave the coefficient unchanged and the tests above would pass
            %vacuously. This test evaluates the ORACLE ONLY (no production code) under
            %each targeted wiring error and requires every one to move the posterior
            %mean by at least MIN_EFFECT, which is far above TOL.
            f = localSingFixture();
            p = f.sd_u.^2; e = f.sd_e.^2; i = f.sd_i.^2;
            n = 12;  %a representative trial count inside the observed range
            O = @PsyRATIndependentOracle.dCoefficientOneFacet;
            G = @PsyRATIndependentOracle.gCoefficientOneFacet;
            D0 = mean(O(p, e, i, n));
            G0 = mean(G(p, e, n));
            %Not listed: exchanging the residual and the trial term inside D. Both
            %sit in D's error at the same divisor n', so Table 2's D is symmetric in
            %them and no fixture can detect that swap in D; it is detectable in G
            %(G_residTrialSwap below), where only one of the two appears.
            moves = struct( ...
                'D_vs_G',             abs(D0 - G0), ...                  %coefficient type
                'D_trialDropped',     abs(D0 - mean(O(p, e, 0*i, n))), ...
                'D_personResidSwap',  abs(D0 - mean(O(e, p, i, n))), ...
                'D_nDoubled',         abs(D0 - mean(O(p, e, i, 2*n))), ...
                'G_trialSubtracted',  abs(G0 - mean(G(p, e - i, n))), ...
                'G_residTrialSwap',   abs(G0 - mean(G(p, i, n))), ...
                'G_personResidSwap',  abs(G0 - mean(G(e, p, n))), ...
                'G_nDoubled',         abs(G0 - mean(G(p, e, 2*n))));
            names = fieldnames(moves);
            for k = 1:numel(names)
                tc.verifyGreaterThan(moves.(names{k}), tc.MIN_EFFECT, ...
                    sprintf('sing fixture is insensitive to wiring error %s', names{k}));
            end

            %Test-retest: swapping any two of the seven components, or using
            %n'_o = 2 instead of the default 1, must move every coefficient.
            t = localTrtFixture();
            comps = {'p', 'o', 'i', 'pi', 'po', 'oi', 'poi_e'};
            V = struct();
            for k = 1:numel(comps); V.(comps{k}) = t.var.(comps{k}); end
            for reltype = 1:3
                for gcoeff = 1:2
                    base = mean(localTrtOracle(V, reltype, gcoeff, 8, 1));
                    tc.verifyGreaterThan(abs(base - ...
                        mean(localTrtOracle(V, reltype, gcoeff, 8, 2))), tc.MIN_EFFECT, ...
                        sprintf('trt reltype %d gcoeff %d is insensitive to n''_o', ...
                        reltype, gcoeff));
                    for a = 1:numel(comps)
                        for b = a+1:numel(comps)
                            W = V;
                            W.(comps{a}) = V.(comps{b});
                            W.(comps{b}) = V.(comps{a});
                            moved = abs(base - mean(localTrtOracle(W, reltype, gcoeff, 8, 1)));
                            %A swap of two components that enter this coefficient
                            %symmetrically AT n'_o = 1 (for example two terms that both
                            %sit in the error at the same divisor) cannot move it here.
                            %Some of those swaps become visible at n'_o = 2, which
                            %trtTwoOccasionCompositeMatchesOracle exercises. Only swaps
                            %that change the formula's value at the population
                            %component values are required to be detectable.
                            if localSwapMatters(reltype, gcoeff, comps{a}, comps{b})
                                tc.verifyGreaterThan(moved, tc.MIN_EFFECT, ...
                                    sprintf('trt reltype %d gcoeff %d insensitive to swap %s/%s', ...
                                    reltype, gcoeff, comps{a}, comps{b}));
                            end
                        end
                    end
                end
            end
        end

        %NOTE ON 'sing_diff'. PsyRATIndependentOracle does provide Table 6 one-facet
        %difference coefficients (diffGOneFacet, diffDOneFacet). They are not wired
        %into this class: the 'sing_diff' branch reads bivariate variance-covariance
        %draws, a log-scale residual SD and a residual covariance from several storage
        %formats, and passes per-event mean trial counts as the two n' values. Building
        %a faithful fabricated fixture for that branch is a separate piece of work.
    end
end

%% ============================================================ 'sing' helpers

function f = localSingFixture()
%Fabricated posterior draws for the one-facet model, plus a trial-count layout.
%
%Component SDs are centered on clearly different values so that any swap or drop
%is visible: person 1.0, residual (person x trial, error) 2.0, trial main effect
%1.5. As variances that is 1.00, 4.00 and 2.25. Each draw is jittered a little so
%that the posterior mean and the quantiles are not degenerate (a constant draw
%vector would make ll = m = ul and hide a quantile-edge error).
s = RandStream('mt19937ar', 'Seed', TestRelsummaryIndependentOracle.SEED);
N = TestRelsummaryIndependentOracle.NDRAW;
f.mu   = 5.0 + 0.10 * randn(s, N, 1);
f.sd_u = 1.0 + 0.05 * randn(s, N, 1);
f.sd_e = 2.0 + 0.10 * randn(s, N, 1);
f.sd_i = 1.5 + 0.08 * randn(s, N, 1);

%Four participants with 8, 11, 12 and 16 trials. With the cutoff of .62,
%dependability is first reached near n' = 11 and generalizability near n' = 7, so
%the retained set differs between the two coefficient types, and the published
%"overall" coefficient is evaluated at a trial count (the mean over retained
%participants) that differs from the cutoff. The counts are unevenly spaced on
%purpose: the mean and the median of each retained set differ (13 against 12
%for {11, 12, 16}; 11.75 against 11.5 for all four), so a design point taken
%at the median where the mean was requested fails. One count equals the
%dependability cutoff, so "retained when the count is at least the cutoff" is
%told apart from "more than the cutoff". localCheckSing asserts the first
%property on the retained set it actually finds.
f.ids = {'p1'; 'p2'; 'p3'; 'p4'};
f.counts = [8; 11; 12; 16];
end

function pd = localSingData(f)
%Build the psyrat_data struct psyrat_relsummary reads for the 'sing' key. The
%layout follows the plain one-facet estimation output (REL.out columns of draws,
%REL.data as a long table with one row per trial).
id = {}; meas = [];
for k = 1:numel(f.ids)
    id = [id; repmat(f.ids(k), f.counts(k), 1)]; %#ok<AGROW>
    meas = [meas; 0.1 * (1:f.counts(k))'];      %#ok<AGROW> values are not read
end
rel = struct();
rel.analysis = 'ic';
rel.groups = 'none';
rel.events = 'none';
rel.data = table(id, meas, 'VariableNames', {'id', 'meas'});
rel.out = struct();
rel.out.labels = {'measure'};
rel.out.mu = f.mu;
rel.out.sig_u = f.sd_u;      %between-person SD draws
rel.out.sig_e = f.sd_e;      %person x trial + error SD draws
rel.out.sig_trl = f.sd_i;    %trial main-effect SD draws
pd = localHeaders(struct('rel', rel));
end

function localCheckSing(tc, gcoeff)
f = localSingFixture();
pd = localSingData(f);
[out, err] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
    'meascutoff', 2, 'gcoeff', gcoeff, 'CI', tc.CI, 'interactive', false, ...
    'depcutoff', tc.SING_CUTOFF, 'depcentmeas', 1);
tc.assertEqual(err.nogooddata, 0, 'relsummary reported no usable data');
ev = out.relsummary.group(1).event(1);

%Oracle, as a function of n', on the same draws (squared: SD -> variance).
p = f.sd_u.^2; e = f.sd_e.^2; i = f.sd_i.^2;
if gcoeff == 1
    coef = @(n) PsyRATIndependentOracle.dCoefficientOneFacet(p, e, i, n);
    icc = PsyRATIndependentOracle.iccAbsoluteOneFacet(p, e, i);
    label = 'dependability';
else
    coef = @(n) PsyRATIndependentOracle.gCoefficientOneFacet(p, e, n);
    icc = PsyRATIndependentOracle.iccRelativeOneFacet(p, e);
    label = 'generalizability';
end

%(1) Trial cutoff: the first n' whose posterior mean reaches the threshold
%(meascutoff = 2 requests the point estimate), searched over the same range the
%orchestrator documents (1 to the largest observed count plus 1000).
nmax = max(f.counts) + 1000;
expCut = localFirstReaching(coef, nmax, tc.SING_CUTOFF);
tc.assertGreaterThan(expCut, 1, 'fixture: the cutoff must not be reached at n'' = 1');
tc.assertLessThanOrEqual(expCut, max(f.counts), ...
    'fixture: the cutoff must be reached inside the observed trial range');
tc.verifyEqual(ev.trlcutoff, expCut, ...
    sprintf('sing %s: published trial cutoff differs from the oracle''s', label));

%(2) Coefficient AT the cutoff: published field ev.rel (m = posterior mean,
%ll/ul = quantiles at the credible-interval edges).
localVerifySummary(tc, ev.rel, coef(expCut), ...
    sprintf('sing %s: coefficient at the trial cutoff (ev.rel)', label));

%(3) Overall coefficient: published field ev.dep, evaluated at the mean trial
%count of the participants retained at the cutoff (depcentmeas = 1).
keep = f.counts >= expCut;
tc.assertTrue(any(keep), 'fixture: at least one participant must be retained');
expMeas = mean(f.counts(keep));
tc.assertGreaterThan(abs(expMeas - median(f.counts(keep))), 0.1, ...
    'fixture: the retained counts must have different mean and median');
tc.verifyEqual(ev.dep.meas, expMeas, ...
    sprintf('sing %s: design point (mean retained trial count) differs', label));
localVerifySummary(tc, ev.dep, coef(expMeas), ...
    sprintf('sing %s: overall coefficient at the mean retained count (ev.dep)', label));

%(4) ICC: the single-observation row of Table 2 (no divisor).
localVerifySummary(tc, ev.icc, icc, ...
    sprintf('sing %s: ICC (ev.icc)', label));
end

%% ============================================================ 'trt' helpers

function t = localTrtFixture()
%Fabricated posterior draws for the two-facet (persons x trials x occasions)
%test-retest model. Component SDs, chosen so that no two are alike:
%   person 1.0, occasion 0.6, trial 0.9, person x trial 0.7,
%   person x occasion 0.5, occasion x trial 0.4, residual 2.0
%As variances: 1.00, 0.36, 0.81, 0.49, 0.25, 0.16, 4.00.
s = RandStream('mt19937ar', 'Seed', TestRelsummaryIndependentOracle.SEED + 1);
N = TestRelsummaryIndependentOracle.NDRAW;
jit = @(c, r) c + r * c * randn(s, N, 1);   %about 5 percent relative jitter
t.mu         = jit(5.0, 0.02);
t.sd.p       = jit(1.0, 0.05);
t.sd.o       = jit(0.6, 0.05);
t.sd.i       = jit(0.9, 0.05);
t.sd.pi      = jit(0.7, 0.05);
t.sd.po      = jit(0.5, 0.05);
t.sd.oi      = jit(0.4, 0.05);
t.sd.poi_e   = jit(2.0, 0.05);
names = fieldnames(t.sd);
for k = 1:numel(names)
    t.var.(names{k}) = t.sd.(names{k}).^2;   %SD -> variance for the oracle
end

%Five participants, two occasions, with unequal trial counts per occasion
%(rows = participants, columns = occasions T1, T2). The coefficient types reach
%their threshold at several different n' (some coincide), so the retained set
%is not the same in every parameterized case.
t.ids = {'p1'; 'p2'; 'p3'; 'p4'; 'p5'};
t.times = {'T1'; 'T2'};
t.counts = [4 5; 6 7; 8 9; 10 11; 12 12];
end

function pd = localTrtData(t)
id = {}; time = {}; meas = [];
for k = 1:numel(t.ids)
    for o = 1:numel(t.times)
        n = t.counts(k, o);
        id = [id; repmat(t.ids(k), n, 1)];          %#ok<AGROW>
        time = [time; repmat(t.times(o), n, 1)];    %#ok<AGROW>
        meas = [meas; 0.1 * (1:n)'];                %#ok<AGROW> values are not read
    end
end
rel = struct();
rel.analysis = 'trt';
rel.groups = 'none';
rel.events = 'none';
rel.time = t.times;
rel.data = table(id, time, meas, 'VariableNames', {'id', 'time', 'meas'});
rel.out = struct();
rel.out.labels = {'measure'};
rel.out.mu = t.mu;
rel.out.sig_id = t.sd.p;          %person
rel.out.sig_occ = t.sd.o;         %occasion main effect
rel.out.sig_trl = t.sd.i;         %trial main effect
rel.out.sig_trlxid = t.sd.pi;     %person x trial
rel.out.sig_occxid = t.sd.po;     %person x occasion
rel.out.sig_trlxocc = t.sd.oi;    %occasion x trial
rel.out.sig_err = t.sd.poi_e;     %three-way interaction + error
pd = localHeaders(struct('rel', rel));
end

function v = localTrtOracle(V, reltype, gcoeff, ni, no)
%Map (reltype, gcoeff) to the Rocha Table 3 coefficient, on VARIANCES.
%reltype 1 = CE (occasion fixed), 2 = CS (trial fixed), 3 = CES (both random).
O = PsyRATIndependentOracle;
switch reltype
    case 1
        if gcoeff == 1
            v = O.ceD(V.p, V.po, V.pi, V.poi_e, V.i, V.oi, ni, no);
        else
            v = O.ceG(V.p, V.po, V.pi, V.poi_e, ni, no);
        end
    case 2
        if gcoeff == 1
            v = O.csD(V.p, V.pi, V.po, V.poi_e, V.o, V.oi, ni, no);
        else
            v = O.csG(V.p, V.pi, V.po, V.poi_e, ni, no);
        end
    case 3
        if gcoeff == 1
            v = O.cesD(V.p, V.po, V.pi, V.poi_e, V.o, V.i, V.oi, ni, no);
        else
            v = O.cesG(V.p, V.po, V.pi, V.poi_e, ni, no);
        end
end
end

function v = localTrtIcc(V, reltype, gcoeff)
%The ICC rows of Rocha Table 3 (single observation, no divisor).
O = PsyRATIndependentOracle;
switch reltype
    case 1
        if gcoeff == 1
            v = O.ceIccAbsolute(V.p, V.po, V.pi, V.poi_e, V.i, V.oi);
        else
            v = O.ceIccRelative(V.p, V.po, V.pi, V.poi_e);
        end
    case 2
        if gcoeff == 1
            v = O.csIccAbsolute(V.p, V.pi, V.po, V.poi_e, V.o, V.oi);
        else
            v = O.csIccRelative(V.p, V.pi, V.po, V.poi_e);
        end
    case 3
        if gcoeff == 1
            v = O.cesIccAbsolute(V.p, V.po, V.pi, V.poi_e, V.o, V.i, V.oi);
        else
            v = O.cesIccRelative(V.p, V.po, V.pi, V.poi_e);
        end
end
end

function tf = localSwapMatters(reltype, gcoeff, a, b)
%Decide, from the oracle's own formula at the population (undrawn) values, whether
%exchanging components a and b can change this coefficient. Used only to skip
%swaps the formula is symmetric in, so the sensitivity guard never demands the
%impossible. Evaluated at n'_i = 8, n'_o = 1, as in the guard.
pop = struct('p', 1.00, 'o', 0.36, 'i', 0.81, 'pi', 0.49, 'po', 0.25, ...
    'oi', 0.16, 'poi_e', 4.00);
W = pop; W.(a) = pop.(b); W.(b) = pop.(a);
tf = abs(localTrtOracle(pop, reltype, gcoeff, 8, 1) - ...
    localTrtOracle(W, reltype, gcoeff, 8, 1)) > TestRelsummaryIndependentOracle.MIN_EFFECT;
end

function localCheckTrt(tc, reltype, gcoeff, nocc)
%nocc = 1: the default call (no 'noccmode'), single-occasion estimand.
%nocc = 2: 'noccmode', 2 with no 'nocc', which requests a composite over the
%          observed occasions; the fixture has two.
t = localTrtFixture();
pd = localTrtData(t);
args = {'psyrat_data', pd, 'analysis', 'trt', ...
    'meascutoff', 2, 'gcoeff', gcoeff, 'CI', tc.CI, 'interactive', false, ...
    'reltype', reltype, 'relcentmeas', 1};
if nocc == 1
    cutoff = tc.TRT_CUTOFF;
else
    cutoff = tc.TRT_CUTOFF_K2;
    args = [args, {'noccmode', 2}];
end
[out, err] = psyrat_relsummary(args{:}, 'relcutoff', cutoff);
tc.assertEqual(err.nogooddata, 0, 'relsummary reported no usable data');
rs = out.relsummary;
ev = rs.group(1).event(1);
label = sprintf('trt reltype %d gcoeff %d n''_o %d', reltype, gcoeff, nocc);

%The toolbox's default occasion estimand is a single-occasion score, n'_o = 1
%(a settled project ruling). The oracle is evaluated at the n'_o this case
%expects, which is given here rather than read back from the output, so a
%change of the default is reported rather than followed.
tc.verifyEqual(rs.nocc, nocc, [label ': published n''_o differs from the expected value']);

V = t.var;
coef = @(n) localTrtOracle(V, reltype, gcoeff, n, nocc);

%(1) Trial cutoff: first n'_i whose posterior mean reaches the threshold.
nmax = max(t.counts(:)) + 1000;
expCut = localFirstReaching(coef, nmax, cutoff);
tc.assertGreaterThan(expCut, 1, 'fixture: the cutoff must not be reached at n'' = 1');
tc.assertLessThanOrEqual(expCut, max(t.counts(:)), ...
    'fixture: the cutoff must be reached inside the observed trial range');
tc.verifyEqual(ev.trlcutoff, expCut, [label ': published trial cutoff differs']);

%(2) Coefficient at the cutoff: published field ev.relcutoff.
localVerifySummary(tc, ev.relcutoff, coef(expCut), ...
    [label ': coefficient at the trial cutoff (ev.relcutoff)']);

%(3) Overall coefficient: published field ev.rel, at the mean trial count over
%every (participant, occasion) cell of the retained participants. A participant
%is retained only if EVERY occasion reaches the cutoff (relcentmeas = 1: mean).
keep = all(t.counts >= expCut, 2);
tc.assertTrue(any(keep), 'fixture: at least one participant must be retained');
kept = t.counts(keep, :);
expMeas = mean(kept(:));
tc.verifyEqual(ev.rel.meas, expMeas, [label ': design point (mean retained count) differs']);
localVerifySummary(tc, ev.rel, coef(expMeas), ...
    [label ': overall coefficient at the mean retained count (ev.rel)']);

%(4) ICC: the single-observation rows of Table 3 (no divisor), whatever n'_o
%the coefficients above were evaluated at.
localVerifySummary(tc, ev.icc, localTrtIcc(V, reltype, gcoeff), [label ': ICC (ev.icc)']);
end

%% ============================================================ shared helpers

function n = localFirstReaching(coef, nmax, cutoff)
%First n' in 1..nmax whose posterior-mean coefficient reaches cutoff; -1 if none.
n = -1;
for k = 1:nmax
    if mean(coef(k)) >= cutoff
        n = k;
        return;
    end
end
end

function localVerifySummary(tc, pub, draws, what)
%Compare a published {ll, m, ul} triple with the same summary of oracle draws:
%m is the posterior mean, ll and ul the quantiles at (1 - CI)/2 and 1 - (1 - CI)/2.
edge = (1 - tc.CI) / 2;
tc.verifyEqual(pub.m,  mean(draws),            'AbsTol', tc.TOL, [what ', posterior mean (m)']);
tc.verifyEqual(pub.ll, quantile(draws, edge),  'AbsTol', tc.TOL, [what ', lower limit (ll)']);
tc.verifyEqual(pub.ul, quantile(draws, 1-edge),'AbsTol', tc.TOL, [what ', upper limit (ul)']);
end

function pd = localHeaders(pd)
%Fields the summary and its consumers expect on a saved result.
pd.ver = 'test';
pd.proc = struct('interactive', false);
pd.rel.filename = 'relsummary_independent_oracle_fixture';
pd.rel.nchains = 2;
pd.rel.niter = 200;
end
