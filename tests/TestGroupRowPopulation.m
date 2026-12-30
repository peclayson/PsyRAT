classdef TestGroupRowPopulation < PsyRATTestBase
    %Which people a group row describes (G200, G229 row 3; owner rulings of
    %2026-12-24, decisions 2 and 4 of the plan for the audit entries).
    %
    %Analysis 8 (difference score with participant-specific error): the group
    %coefficient and ICC take the error variances AND the error covariance as
    %averages over the participants. Before, the variances were those of a
    %typical participant (b_sigma) and only the covariance was an average, which
    %describes no group of people. The group SEM averages the participants whom
    %the overall table retains. Analysis 6: the group's within-person SD is the
    %posterior mean of the SD, no longer exp(mean(log SD)).
    %
    %The expected values are computed here with plain arithmetic.

    methods (Test)

        function testAnalysis8GroupRowAveragesOverParticipants(testCase)
            % Residual variances .5, 1 and 2 (typical participant: 1) with a
            % residual correlation of .6, one trial per event, person variance of
            % the difference 1, no trial facet. Average variance 7/6, average
            % covariance .7: 1/(1 + 7/3 - 1.4) = .517241. The mixture of the
            % typical variances with the averaged covariance gave .625.
            out = localSummary(localAnalysis8([.5; 1; 2]), 2, .01);
            ds = out.relsummary.group(1).diffscore;
            testCase.verifyEqual(ds.pt, 1/(1 + 7/3 - 1.4), 'AbsTol', 1e-12);
            testCase.verifyEqual(ds.icc_pt, 1/(1 + 7/3 - 1.4), 'AbsTol', 1e-12);
            testCase.verifyEqual([ds.ll ds.ul], [ds.pt ds.pt], 'AbsTol', 1e-12);
            testCase.verifyEqual(ds.trlcutoff.pt, ds.pt, 'AbsTol', 0);
        end

        function testAnalysis8EqualParticipantsKeepTheirValue(testCase)
            % With equal participants the typical one is the average one.
            out = localSummary(localAnalysis8([1; 1; 1]), 2, .01);
            testCase.verifyEqual(out.relsummary.group(1).diffscore.pt, 1/1.8, 'AbsTol', 1e-12);
        end

        function testAnalysis8WithoutCovarianceUsesTheAverageToo(testCase)
            % The default run: no error covariance. 1/(1 + 7/3), was 1/3.
            pd = localAnalysis8([.5; 1; 2]);
            E = cell2mat(pd.rel.out.err_varcov{1}); E(:,1,2) = 0; E(:,2,1) = 0;
            pd.rel.out.err_varcov = {num2cell(E)};
            pd.rel.out.wp_cov_ss = {zeros(size(pd.rel.out.wp_cov_ss{1}))};
            out = localSummary(pd, 2, .01);
            testCase.verifyEqual(out.relsummary.group(1).diffscore.pt, 1/(1 + 7/3), 'AbsTol', 1e-12);
        end

        function testAnalysis8ParticipantsAndEventsStay(testCase)
            % Only the group row changes: participants use their own draws, and the
            % event rows keep the typical participant.
            v = [.5; 1; 2];
            out = localSummary(localAnalysis8(v), 2, .01);
            t = out.relsummary.group(1).diffscore.ssrel_table;
            testCase.verifyEqual(sort(t.dep_pt), sort(1./(1 + 2*v - 1.2*v)), 'AbsTol', 1e-12);
            testCase.verifyEqual(out.relsummary.group(1).event(1).icc.m, 1/2, 'AbsTol', 1e-12);
        end

        function testOlderResultWithoutTheAveragesKeepsItsRoute(testCase)
            % A result that stores no err_varcov has no averages to use.
            pd = localAnalysis8([.5; 1; 2]);
            pd.rel.out = rmfield(pd.rel.out, 'err_varcov');
            out = localSummary(pd, 2, .01);
            testCase.verifyEqual(out.relsummary.group(1).diffscore.pt, 1/3, 'AbsTol', 1e-12);
        end

        function testGroupSemLeavesOutTheExcluded(testCase)
            % Decision 4: the same participants as in the overall table.
            pd = G108DiffFixture.build(G108DiffFixture.groupA());
            out = localSummary(pd, 1, .50);
            t = out.relsummary.group(1).diffscore.ssrel_table;
            in = logical(t.ind2include);
            testCase.assertEqual([sum(in) sum(~in)], [4 2], 'fixture: 4 retained, 2 excluded');
            want = sprintf(' %0.2f SD: %0.2f', mean(t.sem_pt(in)), std(t.sem_pt(in)));
            testCase.assertNotEqual(want, sprintf(' %0.2f SD: %0.2f', mean(t.sem_pt), std(t.sem_pt)));
            tab = psyrat_variancet('psyrat_data', out, 'gui', 0);
            testCase.verifyEqual(tab{3,4}{1}, want);
        end

        function testGroupSemIsDashedWhenNobodyIsRetained(testCase)
            pd = G108DiffFixture.build(G108DiffFixture.groupA());
            out = localSummary(pd, 1, .99);
            testCase.assertFalse(any(out.relsummary.group(1).diffscore.ssrel_table.ind2include));
            tab = psyrat_variancet('psyrat_data', out, 'gui', 0);
            testCase.verifyEqual(tab{3,4}{1}, '---');
        end

        function testAnalysis8RowsNameTheirPopulation(testCase)
            % Event rows: a typical participant. Difference row: the average.
            out = localSummary(G108DiffFixture.build(G108DiffFixture.groupA()), 1, .50);
            tab = psyrat_variancet('psyrat_data', out, 'gui', 0);
            testCase.verifyEqual(tab.Label(:), {'loss (typical participant)'; ...
                'gain (typical participant)'; 'diff score (average over participants)'});
            before = findall(groot, 'Type', 'figure');
            psyrat_ssrelplot('psyrat_data', out, 'stat', 'dep');
            fig = setdiff(findall(groot, 'Type', 'figure'), before);
            testCase.addTeardown(@() close(fig(ishghandle(fig))));
            note = findall(fig, 'Tag', G108DiffFixture.CAPTION_TAG);
            testCase.verifySubstring(strjoin(cellstr(note.String)', ' '), ...
                'error variances averaged over participants');
        end

        function testAnalysis6PrintsTheMeanOfTheSds(testCase)
            % Two draws of the log SD, log(1) and log(4): mean of the SDs 2.5,
            % exp(mean(log SD)) 2.
            base = PsyRATTestDataFactory.makeICSSErrRelDataMultiGroup();
            out = psyrat_relsummary('psyrat_data', base, 'analysis', 'sing_sserr', ...
                'depcutoff', 0.01, 'meascutoff', 2, 'depcentmeas', 1, 'gcoeff', 2, ...
                'CI', 0.95, 'interactive', false);
            for g = 1:numel(out.relsummary.data.g)
                n = numel(out.relsummary.data.g(g).e(1).pop_sdlog);
                x = zeros(n,1); x(1:2:end) = log(4);
                out.relsummary.data.g(g).e(1).pop_sdlog = x;
            end
            want = mean(exp(x));
            testCase.assertGreaterThan(want - exp(mean(x)), .3);
            tab = psyrat_variancet('psyrat_data', out, 'gui', 0);
            testCase.verifySubstring(tab.Group_Within_StdDev{1}, sprintf(' %0.2f CI', want));
            before = findall(groot, 'Type', 'figure');
            psyrat_ptintervalplot('psyrat_data', out, 'stat', 'wit');
            fig = setdiff(findall(groot, 'Type', 'figure'), before);
            testCase.addTeardown(@() close(fig(ishghandle(fig))));
            bars = findall(fig, 'Type', 'errorbar');
            testCase.verifyEqual(bars(1).YData(1), want, 'AbsTol', 1e-12);
            testCase.verifyEqual(bars(1).YData(1) + bars(1).YPositiveDelta(1), ...
                exp(quantile(x, .975)), 'AbsTol', 1e-12, 'the limits stay');
        end

    end
end

function pd = localAnalysis8(v)
%Three participants with residual variances v in both events, correlation .6,
%one trial per event, person variance of the difference 1, no trial facet.
sp = G108DiffFixture.groupA();
sp.ids = {'p1'; 'p2'; 'p3'}; sp.n1 = [1; 1; 1]; sp.n2 = [1; 1; 1];
sp.k = v; sp.s = [1; 1; 1; 1]; sp.sd = [1 1]; sp.Bt = zeros(2);
pd = G108DiffFixture.build(sp);
nd = numel(sp.s);
E = repmat(reshape(mean(v)*[1 .6; .6 1], [1 2 2]), [nd 1 1]);
pd.rel.out.err_varcov = {num2cell(E)};
end

function out = localSummary(pd, gc, cut)
out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_diff_sserr', ...
    'depcutoff', cut, 'meascutoff', 2, 'depcentmeas', 1, 'gcoeff', gc, ...
    'diffgcoeff', gc, 'CI', 0.95, 'interactive', false);
end
