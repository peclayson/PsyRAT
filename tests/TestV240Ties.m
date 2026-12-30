classdef TestV240Ties < matlab.unittest.TestCase
    % Fixed-array regressions for the native tail ESS quantiles.
    methods (TestClassSetup)
        function addEstimationPath(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root,'subroutines','estimation')));
        end
    end

    methods (Test)
        function frozenLowerTieThroughNativeDiagnostics(t)
            x = TestV240Ties.lowerWitness();
            s = sort(x(:));
            t.verifyEqual(s(3:4),[0.027;0.027]);
            t.verifyEqual(nnz(x <= s(3)),4);

            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'assessed');
            t.verifyEqual(d.rhat,1.2786875738049015,'AbsTol',1e-10);
            t.verifyEqual(d.ess_bulk,22.46046527647358,'RelTol',1e-10);
            t.verifyEqual(d.ess_tail,57.02970297029702,'RelTol',1e-10);
            t.verifyEqual(d.mcse_mean,0.03604401612076952,'RelTol',1e-10);

            [draws,c] = psyrat_hmc_sample('diagnostics',x,{'quantity'},.7*ones(1,4));
            t.verifyEmpty(draws);
            t.verifyEqual(c(2,1:6),{'quantity',d.ess_bulk,d.rhat, ...
                d.ess_bulk,d.ess_tail,d.mcse_mean});
        end

        function upperTieControlsTailEss(t)
            x = TestV240Ties.upperWitness();
            x(1,1:2) = [0.015 0.016];
            s = sort(x(:));
            t.verifyEqual(s(45:46),[0.014;0.014]);
            t.verifyEqual(nnz(x <= s(45)),46);

            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'assessed');
            t.verifyEqual(d.ess_tail,53.67272727272726,'RelTol',1e-10);
        end

        function adjacentUnequalUpperBracketInterpolates(t)
            x = TestV240Ties.upperWitness();
            x(1,1:2) = [0.015 0.016];
            next = 0.014 + eps(0.014);
            x(2,1) = next;
            s = sort(x(:));
            t.verifyEqual(s(45:46),[0.014;next]);
            t.verifyEqual(nnz(x <= s(45)),45);
            t.verifyEqual(nnz(x <= s(46)),46);

            % The original interpolation rounds to the upper anchor here.
            % Treating the anchors as tied at the lower value gives a different ESS.
            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'assessed');
            t.verifyEqual(d.ess_tail,53.67272727272726,'RelTol',1e-10);
        end

        function constantUpperIndicatorRemainsUnassessed(t)
            x = TestV240Ties.upperWitness();
            t.verifyTrue(all(max(x,[],1) > min(x,[],1)));
            t.verifyEqual(nnz(x <= 0.014),numel(x));

            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'tail_unassessed');
            t.verifyTrue(isnan(d.ess_tail));
            t.verifyEqual(d.ess_bulk,22.46046527647358,'RelTol',1e-10);
            [draws,c] = psyrat_hmc_sample('diagnostics',x,{'quantity'},.7*ones(1,4));
            t.verifyEmpty(draws);
            t.verifyEqual(c{2,1},'quantity');
            t.verifyTrue(isnan(c{2,2}));
            t.verifyTrue(isnan(c{2,5}));
        end

        function distinctValuesRetainDiagnostics(t)
            x = reshape(1:48,4,12)';
            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'assessed');
            t.verifyEqual(d.rhat,1.650374702260867,'AbsTol',1e-10);
            t.verifyEqual(d.ess_bulk,15.13964599749169,'RelTol',1e-10);
            t.verifyEqual(d.ess_tail,57.02970297029702,'RelTol',1e-10);
            t.verifyEqual(d.mcse_mean,3.7489810527887815,'RelTol',1e-10);
        end

        function frozenChainRemainsInvalid(t)
            x = TestV240Ties.lowerWitness();
            x(:,1) = x(1,1);
            d = psyrat_rank_diagnostics(x);
            t.verifyEqual(d.status,'invalid_or_frozen');
            t.verifyEqual(d.rhat,Inf);
            t.verifyEqual(d.ess_bulk,0);
            t.verifyEqual(d.ess_tail,0);
            t.verifyTrue(isnan(d.mcse_mean));
        end
    end

    methods (Static, Access = private)
        function x = lowerWitness()
            % Exact frozen tie-witness.tsv decimals (12 rows, four ordered chains).
            % SHA-256 74cb1f193574c2b859351037956ab667fb768123db887ccd8b8fff78e9b7e6e8.
            x = [ ...
                0.2 0.21000000000000002 0.22 0.23;
                0.027 0.25 0.26 0.27;
                0.28 0.29000000000000004 0.30000000000000004 0.31;
                0.32 0.33 0.34 0.35;
                0.36 0.027 0.38 0.39;
                0.4 0.41000000000000003 0.42000000000000004 0.43000000000000005;
                0.44 0.45 0.027 0.47000000000000003;
                0.48000000000000004 0.49 0.5 0.51;
                0.52 0.53 0.54 0.55;
                0.56 0.5700000000000001 0.5800000000000001 0.5900000000000001;
                0.6000000000000001 0.61 0.62 0.027;
                0.64 0.65 0.66 0.6699999999999999];
        end

        function x = upperWitness()
            x = -TestV240Ties.lowerWitness();
            x(x == -0.027) = 0.014;
        end
    end
end
