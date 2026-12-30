classdef TestGamma1516DefinitionsCampaign < PsyRATTestBase
    % TestGamma1516DefinitionsCampaign  Monte Carlo definition checks (R4 check
    % A3) at sizes that the unit suite does not run.
    %
    % NOT RUN BY DEFAULT. This file is under tests/integration, which
    % runAllUnitTests leaves out unless that folder or this class is
    % selected. It needs no CmdStan. It draws about 5e8 Gamma variates.
    %
    % WHY IT EXISTS
    %   tests/TestGamma1516Oracle.m shows that the simulation rejects large
    %   planted defects at 400,000 blocks. The defects an implementation or
    %   a reading could plausibly contain are smaller (1 to 2 percent of an
    %   error variance), and at that size the simulation would detect them
    %   with probability 0.4 to 0.98. The unit class covers them with the
    %   stored enumeration references instead. Here the simulation itself is
    %   run at 1.6 million blocks per coefficient kind, where a numpy dry
    %   run of the same design puts each of the four defects below at 10 or
    %   more standard errors (rejection probability above 0.99; sizes in
    %   tests/fixtures/gamma1516_oracle/size_gamma1516_definitions_mc.output.txt).
    %   The fifth realistic defect, the highest-order cross-event covariance
    %   dropped, moves the relative error by 0.03 percent and would need
    %   about 1.75 billion blocks; it is reported here and not asserted. No
    %   simulation of practical size detects it; the enumeration references
    %   do.
    %
    % SCOPE
    %   As for tests/TestGamma1516Oracle.m: agreement shows that the closed
    %   forms follow from the stated model and measurement procedure. It
    %   does not show that the model and procedure are the right
    %   definitions (the shared choices are listed in the header of
    %   tests/helpers/PsyRATGamma1516Oracle.m). Kind names carry the paper's
    %   labels: consistency = CE, stability = CS, combined = CES.
    %
    % CRITICAL VALUE
    %   5.1992 standard errors, the value of the unit class (t with 39
    %   degrees of freedom, family level 0.001 over 150 comparisons), so
    %   that the two classes are read on one scale. This class makes 12
    %   comparisons of a correct value. Every comparison goes through
    %   PsyRATGamma1516Definitions.compare; "not evaluable" fails.

    properties (Constant)
        Replicates = 40
        KindNames = {'consistency', 'stability', 'combined'}
        KindLabels = {'CE', 'CS', 'CES'}
    end

    methods (Test)

        function testRealisticDefectsAreRejectedBySimulation(testCase)
            % Scenario A of the unit class (one moderator at 0.7, trial
            % counts 4 and 6, two occasions), 40 replicates of 40,000 blocks
            % for each kind.
            crit = PsyRATGamma1516Definitions.criticalValue(0.001, 150, testCase.Replicates);
            p = localParams('distinct_blocks_one_moderator');
            z = 0.7;
            ntrials = [4 6];
            nocc = 2;
            out = PsyRATGamma1516Oracle.evaluate(p, struct('ntrials', ntrials, 'nocc', nocc), z);
            comp = PsyRATGamma1516Oracle.components(p, z);
            Q = comp.observationVariancePopulation;
            est = struct();
            for j = 1:3
                kind = testCase.KindNames{j};
                est.(kind) = PsyRATGamma1516Definitions.universeVariances(p, z, ntrials, nocc, kind, ...
                    'Seed', 15161000 + j, 'Replicates', testCase.Replicates, 'BlocksPerReplicate', 40000);
                % The correct oracle agrees, and the run is evaluable.
                mine = out.(kind);
                result = PsyRATGamma1516Definitions.compare( ...
                    [mine.universe, mine.relativeError, mine.absoluteError], est.(kind), crit);
                testCase.verifyEqual(result.outcome, repmat({'agree'}, 1, 3), sprintf( ...
                    '%s (%s): statistics %s; reasons: %s', kind, testCase.KindLabels{j}, ...
                    mat2str(result.statistic, 3), strjoin(result.reason, ' | ')));
            end
            % Defect, kind, index of the variance it moves (1 universe, 2
            % relative, 3 absolute).
            plan = { ...
                'harmonicMultiplier', 'consistency', 2; ...
                'harmonicMultiplier', 'combined', 2; ...
                'remainderOmitted', 'consistency', 2; ...
                'remainderOmitted', 'stability', 2; ...
                'covarianceDroppedOT', 'consistency', 3};
            for i = 1:size(plan, 1)
                wrong = PsyRATGamma1516Defects.projection(comp, Q, ntrials, nocc, plan{i, 1});
                e = est.(plan{i, 2});
                t = (wrong.(plan{i, 2})(plan{i, 3}) - e.mean(plan{i, 3})) / e.se(plan{i, 3});
                testCase.verifyGreaterThan(abs(t), crit, sprintf( ...
                    'Defect %s was not rejected for %s (%s target %d): statistic %.2f.', ...
                    plan{i, 1}, plan{i, 2}, e.names{plan{i, 3}}, plan{i, 3}, t));
            end
            % Reported, not asserted: beyond the reach of simulation.
            wrong = PsyRATGamma1516Defects.projection(comp, Q, ntrials, nocc, 'covarianceDroppedPOT');
            e = est.consistency;
            t = (wrong.consistency(2) - e.mean(2)) / e.se(2);
            testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
                ['Highest-order covariance dropped: relative shift %.4f percent of the CE relative error, ' ...
                'statistic %.2f at 1.6 million blocks (not detectable by simulation; covered by the enumeration references).'], ...
                100 * (wrong.consistency(2) / out.consistency.relativeError - 1), t));
        end

        function testCheckA3SizedFromAPilotAtTheRealisticPriorMedians(testCase)
            % The sizing entry point end to end, at the first parameter set
            % that R4 names for check A3 (the medians of the realistic-region
            % priors), with a small design: a pilot run, the number of
            % blocks forecast for a standard error of 0.15 percent of each
            % target (R4's bound), the full run at that size, and the
            % three-valued comparison. A set that is forecast to exceed the
            % budget is reported as not evaluable at that budget and is an
            % unmet assumption of this test, not a pass.
            crit = PsyRATGamma1516Definitions.criticalValue(0.001, 150, testCase.Replicates);
            p = localParams('realistic_prior_medians');
            z = 0;
            ntrials = [6 6];
            nocc = 1;
            budget = 6e6;
            out = PsyRATGamma1516Oracle.evaluate(p, struct('ntrials', ntrials, 'nocc', nocc), z);
            targets = [out.combined.universe, out.combined.relativeError, out.combined.absoluteError];
            pilot = PsyRATGamma1516Definitions.universeVariances(p, z, ntrials, nocc, 'combined', ...
                'Seed', 15161100, 'Replicates', testCase.Replicates, 'BlocksPerReplicate', 2500);
            plan = PsyRATGamma1516Definitions.sizeFromPilot(pilot, 0.0015, budget, targets);
            testCase.log(matlab.unittest.Verbosity.Terse, ['Pilot sizing: ' plan.message]);
            testCase.assumeTrue(plan.withinBudgetAll, plan.message);
            perReplicate = ceil(plan.blocksNeededAll / testCase.Replicates);
            est = PsyRATGamma1516Definitions.universeVariances(p, z, ntrials, nocc, 'combined', ...
                'Seed', 15161101, 'Replicates', testCase.Replicates, 'BlocksPerReplicate', perReplicate);
            result = PsyRATGamma1516Definitions.compare(targets, est, crit);
            testCase.verifyEqual(result.outcome, repmat({'agree'}, 1, 3), sprintf( ...
                'combined (CES): statistics %s; reasons: %s', mat2str(result.statistic, 3), strjoin(result.reason, ' | ')));
            % The standard error reached is near the bound that was asked
            % for. It is itself an estimate from 40 replicates (about 11
            % percent relative error), and the pilot's block SD is an
            % estimate too, hence the margin.
            testCase.verifyLessThan(est.se ./ targets, 0.0015 * 1.5, ...
                'The run did not come near the standard error that the pilot sizing was asked for.');
        end

    end
end

function p = localParams(name)
% Parameter values of one reference case, as row vectors with the Stan names.
here = fileparts(fileparts(mfilename('fullpath')));
doc = jsondecode(fileread(fullfile(here, 'fixtures', 'gamma1516_oracle', 'gamma1516_oracle_reference.json')));
found = [];
for k = 1:numel(doc.cases)
    if iscell(doc.cases)
        c = doc.cases{k};
    else
        c = doc.cases(k);
    end
    if strcmp(c.name, name)
        found = c;
        break
    end
end
if isempty(found)
    error('TestGamma1516DefinitionsCampaign:case', 'Reference case %s not found.', name);
end
raw = found.params;
p = struct();
vectors = {'b', 'b_dim', 'b_sigma', 'b_sigma_dim', 'sd_id', 'sd_occ', 'sd_trl', 'sd_oid', 'sd_tid', 'sd_to'};
for k = 1:numel(vectors)
    p.(vectors{k}) = reshape(double(raw.(vectors{k})), 1, []);
end
p.cor_id = double(raw.cor_id);
scalars = {'cor_o', 'cor_t', 'cor_po', 'cor_pt', 'cor_ot'};
for k = 1:numel(scalars)
    p.(scalars{k}) = double(raw.(scalars{k}));
end
end
