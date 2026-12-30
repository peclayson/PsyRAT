classdef TestRecoveryConvergenceGate < PsyRATTestBase
    % Every live recovery class must look at convergence before it asserts recovery
    % (G220, stage 1). CmdStan classes call psyrat_assume_converged; native classes get the
    % check through psyrat_test_record_native_diagnostics. Text check only; no fit runs.
    methods (Test)
        function testEveryRecoveryClassHasAConvergenceGate(testCase)
            folder = fullfile(testCase.projectRoot(), 'tests', 'integration');
            files = dir(fullfile(folder, 'Test*Recovery.m'));
            testCase.assertNotEmpty(files);
            % classes that already carry their own, older gate (left as they are)
            exempt = {'TestGammaDynamicTwoFacetLsRecovery.m', ...
                'TestGammaTwoFacetDynrelSserrLsRecovery.m'};
            missing = {};
            for k = 1:numel(files)
                if any(strcmp(files(k).name, exempt)), continue; end
                txt = fileread(fullfile(files(k).folder, files(k).name));
                if isempty(regexp(txt, ['psyrat_assume_converged\(|' ...
                        'psyrat_test_record_native_diagnostics\('], 'once'))
                    missing{end+1} = files(k).name; %#ok<AGROW>
                end
            end
            testCase.verifyEmpty(missing, sprintf( ...
                'Recovery classes with no convergence gate (%d): %s', ...
                numel(missing), strjoin(missing, ', ')));
        end

        function testNativeHelperEndsWithTheGate(testCase)
            txt = fileread(fullfile(testCase.projectRoot(), 'tests', 'helpers', ...
                'psyrat_test_record_native_diagnostics.m'));
            testCase.verifyNotEmpty(regexp(txt, 'psyrat_assume_converged\(', 'once'));
        end

        function testTheHelperSkipsWhatDidNotConverge(testCase)
            % a converged table passes, a poor one skips, a missing one fails
            table = {'name', 'n_eff', 'Rhat'; 'mu', 120, 1.00; 'sig', 140, 1.01};
            [outcome, ~, rel] = localTry(table);
            testCase.verifyEqual(outcome, 'passed');
            testCase.verifyEqual(rel.out.conv.converged, 1);
            table{2,3} = 1.2;
            [outcome, text] = localTry(table);
            testCase.verifyEqual(outcome, 'skipped');
            testCase.verifySubstring(text, '[PsyRAT:nonconverged] stand-in');
            testCase.verifyEqual(localTry([]), 'failed');
        end
    end
end

function [outcome, text, rel] = localTry(table)
%A test cannot make a second TestCase while it runs, so a struct with the two
%methods that the helper calls stands in for it.
inner = struct( ...
    'assertTrue', @(ok, message) localRequire(ok, 'gate:failed', message), ...
    'assumeTrue', @(ok, message) localRequire(ok, 'gate:skipped', message));
rel = struct('nchains', 4, 'out', struct());
if ~isempty(table)
    rel.out.conv.data = table;
end
outcome = 'passed'; text = '';
try
    rel = psyrat_assume_converged(inner, rel, 'stand-in');
catch ME
    if ~startsWith(ME.identifier, 'gate:')
        rethrow(ME);
    end
    outcome = extractAfter(ME.identifier, 'gate:'); text = ME.message;
end
end

function localRequire(ok, id, message)
if ~ok
    error(id, '%s', message);
end
end
