classdef PsyRATGamma1516Defects
    % PsyRATGamma1516Defects  Deliberately WRONG versions of the projection of
    % Gamma analyses 15 and 16, each with one named defect, for the tests of
    % the oracle. Nothing here is a reference: these are the errors that the
    % checks must catch.
    %
    % The projection of specification section 5
    % (documentation/gamma_dynamic_twofacet_derivation.md) is written out in
    % its direct form, A/n_1 + B/n_2 - 2*h*C per trial-indexed component, so
    % that each defect is one visible change. With defect 'none' it is the
    % oracle's projection by the plain contrast route.
    %
    % Used by tests/TestGamma1516Oracle.m (against the stored enumeration
    % references and against the unit-size simulation) and by
    % tests/integration/TestGamma1516DefinitionsCampaign.m (against the
    % simulation at a size that detects the small defects). This file calls
    % no toolbox function.
    %
    % Defects
    %   'none'                  no defect
    %   'harmonicMultiplier'    cross-covariance multiplier
    %                           h = (n_1 + n_2)/(2*n_1*n_2), the reciprocal of
    %                           the harmonic mean of the two trial counts
    %                           (the form of Rocha et al., 2026, Table 6), in
    %                           place of the nested overlap
    %                           min(n_1, n_2)/(n_1*n_2) of the derivation. The
    %                           two agree for equal counts. Which of them the
    %                           toolbox should use is a code-versus-paper
    %                           question for the owner; it is a "defect" here
    %                           only in the sense that it is not what the
    %                           derivation document specifies.
    %   'remainderOmitted'      the highest-order mean component R left out of
    %                           the residual slot (E = Q in place of R + Q)
    %   'covarianceDroppedT', 'covarianceDroppedPT', 'covarianceDroppedOT',
    %   'covarianceDroppedPOT'  the cross-event covariance of that component
    %                           set to zero, as if the events did not share
    %                           the trial levels
    %   'occasionDividedTwice'  the person-by-occasion component divided by
    %                           the number of occasions twice

    properties (Constant)
        Names = {'none', 'harmonicMultiplier', 'remainderOmitted', 'covarianceDroppedT', ...
            'covarianceDroppedPT', 'covarianceDroppedOT', 'covarianceDroppedPOT', 'occasionDividedTwice'};
    end

    methods (Static)

        function wrong = projection(comp, obsVar, ntrials, nocc, defect)
            % PROJECTION  Universe-score, relative, and absolute error
            % variances of the three kinds with one named defect.
            %
            %   comp     struct with eventVariance (2-by-7) and covariance
            %            (1-by-7); component order P, O, T, PO, PT, OT, POT
            %   obsVar   1-by-2 observation variances
            %   ntrials  [n_1 n_2];  nocc  n_o
            %   defect   one of Names
            %
            %   Output: struct with fields consistency (CE), stability (CS),
            %   and combined (CES), each a 1-by-3 row
            %   [universe, relative error, absolute error].
            A = comp.eventVariance(1, :);
            B = comp.eventVariance(2, :);
            C = comp.covariance;
            n1 = ntrials(1);
            n2 = ntrials(2);
            h = min(n1, n2) / (n1 * n2);
            R = [A(7), B(7)];
            poDivisor = nocc;
            switch defect
                case 'none'
                    % the projection as specified
                case 'harmonicMultiplier'
                    h = (n1 + n2) / (2 * n1 * n2);
                case 'remainderOmitted'
                    R = [0, 0];
                case 'covarianceDroppedT'
                    C(3) = 0;
                case 'covarianceDroppedPT'
                    C(5) = 0;
                case 'covarianceDroppedOT'
                    C(6) = 0;
                case 'covarianceDroppedPOT'
                    C(7) = 0;
                case 'occasionDividedTwice'
                    poDivisor = nocc ^ 2;
                otherwise
                    error('PsyRATGamma1516Defects:defect', 'Unknown defect.');
            end
            P = A(1) + B(1) - 2 * C(1);
            O = (A(2) + B(2) - 2 * C(2)) / nocc;
            T = A(3) / n1 + B(3) / n2 - 2 * h * C(3);
            PO = (A(4) + B(4) - 2 * C(4)) / poDivisor;
            PT = A(5) / n1 + B(5) / n2 - 2 * h * C(5);
            OT = (A(6) / n1 + B(6) / n2 - 2 * h * C(6)) / nocc;
            E = ((R(1) + obsVar(1)) / n1 + (R(2) + obsVar(2)) / n2 - 2 * h * C(7)) / nocc;
            wrong = struct();
            wrong.consistency = [P + PO, PT + E, PT + E + T + OT];
            wrong.stability = [P + PT, PO + E, PO + E + O + OT];
            wrong.combined = [P, PT + PO + E, PT + PO + E + T + O + OT];
        end

    end
end
