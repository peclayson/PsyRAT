classdef TestSubjDiffParticipantOrder < PsyRATTestBase
    % G223 (B): the per-participant checks of the live recovery classes match each coefficient to
    % the participant's true value BY ID. A stand-in fitter returns a table whose rows are in
    % another order than the simulated ids (the order of the real ssrel_table is not promised).
    methods (Test)
        function testMatchingById(testCase)
            [ids, trueGen] = localTruth();
            tab = localStandInFitter(ids, trueGen, false);
            rho = psyrat_rank_corr_by_id(tab.id, tab.gen_pt, ids, trueGen);
            testCase.verifyEqual(rho, 1, 'AbsTol', 1e-12);
        end

        function testHandingOneParticipantsCoefficientToAnotherIsDetected(testCase)
            [ids, trueGen] = localTruth();
            tab = localStandInFitter(ids, trueGen, true);   % coefficients reversed over the ids
            rho = psyrat_rank_corr_by_id(tab.id, tab.gen_pt, ids, trueGen);
            testCase.verifyLessThan(rho, 0.6);
        end

        function testPairingByRowPositionOrSortingBothIsWrong(testCase)
            % controls: pairing by row position fails a correct table, and sorting the
            % table and the truth separately passes one with swapped participants
            [ids, trueGen] = localTruth();
            tab = localStandInFitter(ids, trueGen, false);
            pos = psyrat_rank_corr_by_id(string(1:6), tab.gen_pt, string(1:6), trueGen);
            testCase.verifyLessThan(pos, 0.6);   % rank correlation by position is about -.03
            swapped = localStandInFitter(ids, trueGen, true);
            both = psyrat_rank_corr_by_id(string(1:6), sort(swapped.gen_pt), string(1:6), sort(trueGen));
            testCase.verifyEqual(both, 1, 'AbsTol', 1e-12);
        end

        function testMissingOrDuplicateIdsError(testCase)
            [ids, trueGen] = localTruth();
            tab = localStandInFitter(ids, trueGen, false);
            testCase.verifyError(@() psyrat_rank_corr_by_id(tab.id(1:5), tab.gen_pt(1:5), ...
                ids(1:4), trueGen(1:4)), 'psyrat_rank_corr_by_id:unmatched');
            dup = tab.id; dup(2) = dup(1);
            testCase.verifyError(@() psyrat_rank_corr_by_id(dup, tab.gen_pt, ids, trueGen), ...
                'psyrat_rank_corr_by_id:duplicate');
        end
    end
end

function [ids, trueGen] = localTruth()
ids = compose('S%02d', (1:6)');                 % simulated order: sorted
trueGen = [0.55; 0.62; 0.70; 0.78; 0.85; 0.93];
end

function tab = localStandInFitter(ids, trueGen, reversed)
% Stand-in for psyrat_dynrel_summary(...).strata(1).ssrel_table: id and gen_pt, rows out of order.
order = [4 1 6 3 5 2];
est = trueGen + [0.01; -0.01; 0.01; -0.01; 0.01; -0.01];   % near truth, ranks unchanged
if reversed
    est = flipud(est);                          % participant k gets the coefficient of 7-k
end
tab = table(ids(order), est(order), 'VariableNames', {'id', 'gen_pt'});
end
