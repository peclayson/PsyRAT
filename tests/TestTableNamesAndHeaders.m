classdef TestTableNamesAndHeaders < PsyRATTestBase
    %Headers of scripted tables (G198): every table states its chains, and every
    %table that depends on the trial cutoff states the cutoff.

    methods (Test)

        function testScriptedTablesStateCutoffAndChains(testCase)
            %G198: also for CmdStan results, and also in the participants' tables.
            pd = PsyRATTestDataFactory.makeICSummaryData();
            pd.relsummary.depcutoff = .7;
            pd.relsummary.meascutoff = 'Point Estimate';
            pd.rel.nchains = 4; pd.rel.niter = 2000;
            [names, texts] = localReport(testCase, pd, 'ntrials', 5);
            testCase.assertTrue(all(ismember({'cutoff', 'overall', 'curve'}, names)));
            for k = 1:numel(names)
                has = ismember(names{k}, {'cutoff', 'overall'});
                testCase.verifyEqual(count(texts{k}, 'Coefficient cutoff: 0.7'), double(has), names{k});
                testCase.verifyEqual(count(texts{k}, 'Cutoff measure: '), double(has), names{k});
                testCase.verifyEqual(count(texts{k}, 'Chains: 4'), 1, names{k});
            end
            pd = psyrat_relsummary('psyrat_data', G108DiffFixture.build(G108DiffFixture.groupA()), ...
                'analysis', 'sing_diff_sserr', 'depcutoff', .5, 'meascutoff', 2, ...
                'depcentmeas', 1, 'diffgcoeff', 1, 'CI', .95, 'interactive', false);
            pd.rel.nchains = 4; pd.rel.niter = 2000;
            [names, texts] = localReport(testCase, pd);
            for want = {'variance', 'sscoeffs', 'sscoeffs_diff'}
                k = find(strcmp(names, want{1}));
                testCase.assertNumElements(k, 1, want{1});
                testCase.verifyEqual(count(texts{k}, 'Coefficient cutoff: 0.5'), 1, want{1});
                testCase.verifyEqual(count(texts{k}, 'Cutoff measure: '), 1, want{1});
                testCase.verifyEqual(count(texts{k}, 'Chains: 4'), 1, want{1});
            end
        end
    end
end

function [names, texts] = localReport(testCase, pd, varargin)
%The .csv files of a scripted report: table name and text of each.
d = tempname; mkdir(d);
testCase.addTeardown(@() rmdir(d, 's'));
r = psyrat_report(pd, 'outdir', d, 'format', '.csv', varargin{:});
fn = fieldnames(r.tables)';
names = {}; texts = {};
for k = 1:numel(fn)
    f = r.files(endsWith(r.files, ['_' fn{k} '.csv']));
    if isscalar(f)
        names{end+1} = fn{k}; texts{end+1} = fileread(f{1}); %#ok<AGROW>
    end
end
end
