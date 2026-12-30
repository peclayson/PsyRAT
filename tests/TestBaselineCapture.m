classdef TestBaselineCapture < PsyRATTestBase
    % G221: PsyRATBaselineCapture.compareResults on hand-built structures. No
    % CmdStan. The comparison must see cells, size and class changes, added
    % fields and a NaN on one side, and must not call an empty comparison
    % identical. Before G221 the cell case below reported "identical, 0".

    methods (Test)
        function testCellsOfDrawsAreCompared(t)
            a = struct('b', {{1, 2}});
            b = struct('b', {{100, 200}});
            r = PsyRATBaselineCapture.compareResults(a, b);
            t.verifyFalse(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, 198);       % max(|1-100|, |2-200|)
            t.verifyEqual(r.ncompared, 1);
        end

        function testNestedCellsAndStructArraysAreVisited(t)
            a = struct('c', {{{1}, {2}}}, 's', struct('v', {1, 2}));
            b = struct('c', {{{1}, {5}}}, 's', struct('v', {1, 2}));
            r = PsyRATBaselineCapture.compareResults(a, b);
            t.verifyFalse(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, 3);
            b = struct('c', {{{1}, {2}}}, 's', struct('v', {1, 4}));
            r = PsyRATBaselineCapture.compareResults(a, b);
            t.verifyFalse(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, 2);
        end

        function testEqualStructuresStayIdentical(t)
            r = PsyRATBaselineCapture.compareResults(localResult(), localResult());
            t.verifyTrue(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, 0);
            t.verifyEqual(r.ncompared, 3);          % sig_u, b, sub.x (label is text)
            t.verifyEqual(r.ndifferences, 0);
        end

        function testAddedOrMissingFieldIsNotIdentical(t)
            a = struct('x', 1);
            b = struct('x', 1, 'y', 2);
            r = PsyRATBaselineCapture.compareResults(a, b);
            t.verifyFalse(r.bitIdentical);
            t.verifyTrue(any(contains(r.differences, 'y')));
            r = PsyRATBaselineCapture.compareResults(b, a);
            t.verifyFalse(r.bitIdentical);
        end

        function testSizeChangeIsNotIdentical(t)
            r = PsyRATBaselineCapture.compareResults(struct('x', [1 2 3]), struct('x', [1 2 3 4]));
            t.verifyFalse(r.bitIdentical);
            r = PsyRATBaselineCapture.compareResults(struct('x', {{1, 2}}), struct('x', {{1, 2, 3}}));
            t.verifyFalse(r.bitIdentical);
        end

        function testClassChangeIsNotIdentical(t)
            r = PsyRATBaselineCapture.compareResults(struct('x', 1), struct('x', single(1)));
            t.verifyFalse(r.bitIdentical);
        end

        function testNaNOnOneSideIsNotIdentical(t)
            r = PsyRATBaselineCapture.compareResults(struct('x', [1 NaN]), struct('x', [1 2]));
            t.verifyFalse(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, Inf);
            % control: a NaN in the same place on both sides is no difference
            r = PsyRATBaselineCapture.compareResults(struct('x', [1 NaN]), struct('x', [1 NaN]));
            t.verifyTrue(r.bitIdentical);
            t.verifyEqual(r.maxAbsDiff, 0);
        end

        function testNothingComparedIsNotIdentical(t)
            r = PsyRATBaselineCapture.compareResults(struct('label', 'abc'), struct('label', 'abc'));
            t.verifyEqual(r.ncompared, 0);
            t.verifyFalse(r.bitIdentical);
            r = PsyRATBaselineCapture.compareResults(struct(), struct());
            t.verifyFalse(r.bitIdentical);
        end

        function testConvergenceTableIsListedApart(t)
            a = struct('x', [1 2], 'conv', struct('data', {{'hashA'}}));
            b = struct('x', [1 2], 'conv', struct('data', {{'hashB'}}));
            r = PsyRATBaselineCapture.compareResults(a, b);
            t.verifyTrue(r.bitIdentical);
            t.verifyFalse(r.convIdentical);
            t.verifyEqual(r.ncompared, 1);
            r = PsyRATBaselineCapture.compareResults(a, a);
            t.verifyTrue(r.convIdentical);
        end
    end
end

function s = localResult()
s = struct('sig_u', [1; NaN; 3], 'b', {{1, 2; 3, 4}}, ...
    'sub', struct('x', single(2)), 'label', 'abc');
end
