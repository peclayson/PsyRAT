classdef TestUnbalancedDiffDynrelRecovery < PsyRATTestBase
    % Live CmdStan known-truth recovery for the GAUSSIAN non-concurrent dynamic
    % difference designs on DELIBERATELY UNBALANCED data (analysis 12,
    % ic_diff_dynrel, and analysis 13, ic_diff_dynrel_sserrvar). Written for
    % G148: since that change the engine stores the median trial count of each
    % event (REL.out.ntrials_ev) for these designs and the typical-person
    % reference surface is evaluated at that pair instead of at one scalar.
    %
    % The existing recoveries for these two designs (TestDiffDynrelRecovery,
    % TestSubjDiffDynrelRecovery) simulate the same number of trials for both
    % events, so they cannot tell the per-event surface from the scalar one.
    % Here event 1 has 8 trials and event 2 has 80, and the planted variances
    % are chosen so that the two surfaces are far apart at z = 0:
    %   per-event truth: G = 3 / (3 + 9/8 + 6.25/80)   = .714
    %   scalar (n' = 44): G = 3 / (3 + (9 + 6.25)/44)  = .896
    %
    % What each test asserts, in order of strength:
    %   1. the per-event counts reach REL.out.ntrials_ev exactly ([8 80]);
    %   2. the default surface from psyrat_dynrel_summary is the surface at
    %      that pair (equal to a direct calculator call on the same draws) and
    %      is separated from the old scalar for analysis 12. For analysis 13,
    %      compare G and D to independent same-draw event weighting, allowing
    %      genuine equality. The legacy .035117 separation still failed >.05.
    %   3. the default surface is close to the closed-form truth at the pair.
    % Assertion 3 is the recovery claim. Its tolerance is wide (.10) because the
    % difference universe-score variance is estimated from 80 participants;
    % it is still well inside the .18 gap between the two surfaces.
    %
    % The generative model is PsyRAT's own: the trial facet is the within-person,
    % within-event trial POSITION, so positions 9 to 80 exist for event 2 only.
    %
    % Skips cleanly (assumeTrue) when CmdStan/MatlabStan are unavailable, and
    % skips (assume) on a non-converged fit so it cannot pass falsely. Slow
    % (compiles and samples; the analysis 13 fit took 75 minutes on a Linux
    % cluster node); lives in tests/integration so the unit lane excludes it.
    % One data set cannot show how well a design recovers in general: with a
    % correct program, G misses the tolerance at one or more of the three z
    % values in about 15% of data sets like this one. For analysis 13, 80 more
    % data sets were compared with an independent sampler of the same model
    % (finding G164).

    methods (TestClassSetup)
        function configureDependencies(testCase)
            PsyRATCmdStanDependencySetup.configure(testCase);
        end
    end

    methods (TestClassTeardown)
        function cleanupCmdStanArtifacts(testCase)
            base = localCmdStanOutputDir(testCase.projectRoot());
            localCleanupArtifacts(base, 'unbal_diffdyn_group');
            localCleanupArtifacts(base, 'unbal_diffdyn_subj');
        end
    end

    methods (Test)

        function testGroupLevelUnbalancedSurface(testCase)
            % Analysis 12 (group-level, fixed per-event residual). With 700 + 700
            % iterations per chain it did not converge with CmdStan 2.40.0 (G220).
            P = localTruth();
            T = localSimulate(P, 424243, [0 0]);
            rel = localRun(testCase, T, 'unbal_diffdyn_group', {}, 2, 2000);
            testCase.assertEqual(rel.analysis, 'ic_diff_dynrel');
            localAssumeConverged(testCase, rel);
            localCheckSurface(testCase, rel, P);
        end

        function testSubjectLevelUnbalancedReferenceSurface(testCase)
            % Analysis 13 (subject-level): a person scale random effect is
            % added to each event's log residual SD. The reference surface is
            % the typical person's (scale effect 0), so its truth is the same
            % closed form as analysis 12. The run length is PsyRAT's default:
            % two chains of 700 + 700 do not converge with CmdStan 2.40.0 on
            % Linux, and the test was then skipped before its checks (G164).
            P = localTruth();
            T = localSimulate(P, 515152, [0.4 0.3]);
            rel = localRun(testCase, T, 'unbal_diffdyn_subj', {'sserrvar', 2}, 4, 5000);
            testCase.assertEqual(rel.analysis, 'ic_diff_dynrel_sserrvar');
            localAssumeConverged(testCase, rel);
            summ = localCheckSurface(testCase, rel, P);
            % the per-participant table is still produced, one row each
            testCase.verifyEqual(height(summ.strata(1).ssrel_table), P.nsub);
        end

    end
end

% --- truth, simulation, fit ---------------------------------------------------

function P = localTruth()
P.nsub  = 80;
P.n     = [8 80];                     % trials per event: unbalanced on purpose
P.Sp    = [6 4.5; 4.5 6];             % person event var-cov; difference variance 3
P.uni   = P.Sp(1,1) + P.Sp(2,2) - 2*P.Sp(1,2);
P.mu    = [5 2];                      % cell means
P.bmean = [1.0 0.5];                  % mean dimension slopes
P.a     = [log(3) log(2.5)];          % log residual SD at z = 0
P.bsig  = [0.25 -0.10];               % log residual SD dimension slopes
P.st    = [1.5 1.2];                  % trial SDs (independent across events)
P.zgrid = [-1 0 1];
end

function T = localSimulate(P, seed, sds)
% Long-format table (id, meas, event, dim1). sds = between-person SDs of the
% log residual SD per event; [0 0] gives the group-level model.
rng(seed, 'twister');
zraw = randn(P.nsub,1); zsub = (zraw - mean(zraw)) / std(zraw);
Lp = chol(P.Sp, 'lower');
nu_p = (Lp * randn(2, P.nsub))';
delta = [randn(P.nsub,1)*sds(1), randn(P.nsub,1)*sds(2)];
ntmax = max(P.n);
beta_t = [randn(ntmax,1)*P.st(1), randn(ntmax,1)*P.st(2)];

nrow = P.nsub * sum(P.n);
ids = cell(nrow,1); ev = cell(nrow,1); meas = zeros(nrow,1); dim1 = zeros(nrow,1);
events = {'gain', 'loss'};
r = 0;
for p = 1:P.nsub
    for e = 1:2
        for t = 1:P.n(e)
            r = r + 1;
            mn = P.mu(e) + P.bmean(e)*zsub(p) + nu_p(p,e) + beta_t(t,e);
            sg = exp(P.a(e) + P.bsig(e)*zsub(p) + delta(p,e));
            ids{r} = sprintf('S%02d', p);
            ev{r} = events{e};
            meas(r) = mn + randn*sg;
            dim1(r) = zsub(p);
        end
    end
end
T = table(ids, meas, ev, dim1, 'VariableNames', {'id', 'meas', 'event', 'dim1'});
end

function rel = localRun(testCase, dataTbl, tag, extra, nchains, niter)
outDir = fullfile(localCmdStanOutputDir(testCase.projectRoot()), tag);
if ~exist(outDir, 'dir'), mkdir(outDir); end
rel = psyrat_computevarcomp( ...
    'data', dataTbl, ...
    'dynrel', 2, ...
    'diffest', 2, ...
    extra{:}, ...
    'chains', nchains, ...
    'warmup', niter, ...
    'sampling', niter, ...
    'seed', 12345, ...
    'verbose', 1, ...
    'showgui', 1, ...
    'cmdstanoutdir', outDir);
end

function localAssumeConverged(testCase, rel)
% A non-converged fit is filtered (Incomplete), never a false pass.
psyrat_assume_converged(testCase, rel, 'unbalanced diff dynrel');
end

function summ = localCheckSurface(testCase, rel, P)
% (1) the engine stored the per-event counts of the unbalanced design
testCase.verifyEqual(rel.out.ntrials_ev(:,1)', P.n, ...
    'Per-event trial counts did not reach REL.out.ntrials_ev.');

% (2) the default summary surface is the surface at that pair
summ = psyrat_dynrel_summary(rel, 'CI', .95, 'ngrid', 9);
st = summ.strata(1);
testCase.verifyEqual(st.obs_ev, P.n, ...
    'The summary did not evaluate the surface at the stored pair.');

idvc = cell2mat(rel.out.id_varcov{1});
trvc = cell2mat(rel.out.trl_varcov{1});
bsg  = cell2mat(rel.out.b_sigma{1});
bsd  = cell2mat(rel.out.b_sigma_dim{1});
common = {'id_varcov', idvc, 'trl_varcov', trvc, 'b_sigma', bsg, ...
    'b_sigma_dim', bsd, 'ndim', 1, 'z1', st.z1, 'CI', .95};
pair = psyrat_rel_diffdynrel(common{:}, 'obs', P.n);
testCase.verifyEqual(st.G.pt(:), pair.G.pt(:), 'AbsTol', 1e-10, ...
    'The summary surface is not the per-event surface on the same draws.');
scalarN = round(sum(P.n) / 2);        % what the surface used before G148
scal = psyrat_rel_diffdynrel(common{:}, 'obs', scalarN);
is13 = strcmp(rel.analysis,'ic_diff_dynrel_sserrvar');
if is13
    testCase.assertEqual(numel(st.z1),9);
    testCase.assertEqual(size(bsg,1),4*5000);
    gaussian13CountCheck(rel.out,st.z1,P.n,pair,summ);
    gaussian13CountCheck(rel.out,st.z1,scalarN,scal);
    for counts = {P.n,fliplr(P.n),scalarN}
        n = counts{1};
        s = psyrat_dynrel_summary(rel,'CI',.95,'ngrid',9,'obs',n);
        d = psyrat_rel_diffdynrel(common{:},'obs',n);
        gaussian13CountCheck(rel.out,st.z1,n,d,s);
    end
else
    testCase.verifyGreaterThan(min(abs(pair.G.pt(:) - scal.G.pt(:))), 0.05, ...
        'Design is not discriminating: per-event and scalar surfaces coincide.');
end

% (3) recovery: the per-event surface on the recovered draws against the
% closed-form truth at the planted values and the planted counts
rec = psyrat_rel_diffdynrel(common{1:10}, 'z1', P.zgrid, 'CI', .95, 'obs', P.n);
if is13, gaussian13CountCheck(rel.out,P.zgrid,P.n,rec); end
for k = 1:numel(P.zgrid)
    wp1 = exp(P.a(1) + P.bsig(1)*P.zgrid(k))^2;
    wp2 = exp(P.a(2) + P.bsig(2)*P.zgrid(k))^2;
    Gtrue = P.uni / (P.uni + wp1/P.n(1) + wp2/P.n(2));
    Gold  = P.uni / (P.uni + (wp1 + wp2)/scalarN);
    fprintf('   z=%+.1f  G hat=%.3f  truth (per-event)=%.3f  truth (scalar)=%.3f\n', ...
        P.zgrid(k), rec.G.pt(k), Gtrue, Gold);
    testCase.verifyEqual(rec.G.pt(k), Gtrue, 'AbsTol', 0.10, sprintf( ...
        'Recovered G(z=%+.1f) is far from the per-event truth.', P.zgrid(k)));
end
end

function outdir = localCmdStanOutputDir(projectRoot)
outdir = fullfile(projectRoot, 'tests', 'integration', 'cmdstan_artifacts');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
end

function localCleanupArtifacts(baseDir, tag)
% Remove this class's own fit folder; best-effort.
p = fullfile(baseDir, tag);
if isfolder(p)
    try
        rmdir(p, 's');
    catch
        warning('tests:cleanupDirFailed', ...
            ['Could not remove recovery artifact directory ''%s''. ', ...
            'How to fix: close any process using it and delete it manually.'], p);
    end
end
end
