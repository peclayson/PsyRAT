classdef TestGammaDynamicTwoFacetLsRecovery < PsyRATTestBase
    % Prospective live recovery for new nonconcurrent Gamma LS analyses 15/16.
    % Four single-threaded chains; independent generator and moment oracle.
    % Dependencies, sampler failures, and imprecise target draws fail explicitly.
    % The 250/250 pilot is a separate harness mode, never an acceptance test.
    % Full main/replicate use 1000 warmup and 4000 retained draws per chain.
    % The length increase was declared after the 250/250 2D computational pilot;
    % historical 1500-draw protocols and their failures remain archived.
    % Evidence is retained under PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR (or tempdir).
    % Since Unit 7 (2026-11-19) acceptance follows the adopted policy of
    % R4_SPEC_CONSOLIDATED.md, section 3.2, including the production gate on
    % the fitted result; the withdrawn 2% rule is no longer asserted.
    methods (TestClassSetup)
        function requireDependencies(testCase)
            p=PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan)&&isfolder(p.matlabstan)&&isfolder(p.mpm), ...
                'Live recovery requires CmdStan, bundled MatlabStan, and MatlabProcessManager.');
            addpath(genpath(p.matlabstan)); addpath(genpath(p.mpm));
            setenv('PSYRAT_TEST_CMDSTAN_PATH',p.cmdstan); setenv('STAN_HOME',p.cmdstan);
        end
    end
    methods (Test)
        function testPopulationComponentsAndPrecision(testCase)
            c=PsyRATGammaDynamicTwoFacetRecovery.configuration('main',false);
            [rel,~,report]=PsyRATGammaDynamicTwoFacetRecovery.run(c,localDestination('population_main'));
            testCase.verifyEqual(rel.analysis,'ic_diff_dynrel_trt');
            localVerifyReport(testCase,report);
        end
        function testSubjectComponentsAndPrecision(testCase)
            c=PsyRATGammaDynamicTwoFacetRecovery.configuration('replicate',true);
            [rel,~,report]=PsyRATGammaDynamicTwoFacetRecovery.run(c,localDestination('subject_replicate'));
            testCase.verifyEqual(rel.analysis,'ic_diff_dynrel_sserrvar_trt');
            testCase.verifyTrue(isfield(rel.out,'ssinfo'),'Missing participant identity contract.');
            localVerifyReport(testCase,report);
        end
    end
end

function localVerifyReport(testCase,r)
% Acceptance under the adopted policy (R4_SPEC_CONSOLIDATED.md, section 3.2;
% section 3.1, "Further requirements", first bullet). Every threshold is read
% from psyrat_gamma_difftrt_policy, never retyped. The earlier checks (the
% 2% rule, MCSE below 5% of the SD for every target with strict
% inequalities, E-BFMI above .3 by the old normalization) are withdrawn as
% acceptance criteria; the report keeps their outcomes under 'legacy_' names
% as recorded history, and nothing here asserts them.
P=psyrat_gamma_difftrt_policy();
testCase.verifyTrue(all(r.extraction.relative_error<1e-10),'Raw extraction identity failed.');
testCase.verifyLessThan(r.component_max_relative_error,1e-9);
% Part 1, sampler diagnostics, through psyrat_nuts_diag (section 3.2,
% lines 382-388). Positive form: an unavailable value cannot pass. This is
% the helper's reading from the configured tree-depth limit; the gate's
% own Part 1 (recorded limit, CmdStan echo) is inside gate_passed below.
testCase.verifyTrue(r.sampler.available,'Sampler diagnostics are unavailable.');
testCase.verifyTrue(r.sampler.n_divergent_total<=P.gate.divergent_max, ...
    'Divergent transitions prohibit acceptance.');
testCase.verifyTrue(r.sampler.n_max_depth_total<=P.gate.treedepth_saturated_max, ...
    'Maximum tree depth reached.');
testCase.verifyTrue(r.sampler.ebfmi_min>=P.gate.ebfmi_min,'Low per-chain E-BFMI.');
% DESCRIPTION ONLY, never a verification: the helper's own targets whose
% policy row fails. The helper's target list is wider than the gated set of
% section 3.2 and its rows apply the endpoint rule to unprinted intervals,
% so these rows are logged for the record and decide nothing.
failing=find(~r.diagnostics.policy_row_ok);
detail=cell(1,numel(failing));
for k=1:numel(failing)
    detail{k}=sprintf('%s [%s]',r.diagnostics.quantity{failing(k)},r.diagnostics.policy_reason{failing(k)});
end
testCase.log(matlab.unittest.Verbosity.Terse,sprintf( ...
    'Descriptive policy rows failing (%d of %d helper targets; not a gate): %s', ...
    numel(failing),height(r.diagnostics),strjoin(detail,', ')));
% The production gate on the fitted result: the only judge of the
% precision of reported quantities.
verdict=r.gate.(r.gate_analysis);
testCase.verifyTrue(r.gate_passed,sprintf('Production gate (%s) did not pass: %s', ...
    r.gate_analysis,strjoin(reshape(verdict.reasons,1,[]),'; ')));
testCase.verifyTrue(r.sampling_ok,'Sampling is not adequate under the adopted policy.');
testCase.verifyTrue(r.recovery_ok, ...
    'A planted value lies four or more posterior SDs from the posterior mean.');
testCase.verifyTrue(r.accepted,'The complete prospective recovery gate did not pass.');
end

function destination=localDestination(tag)
base=getenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR');
if isempty(base), base=fullfile(tempdir,'psyrat_gamma_dynamic_recovery'); end
if ~isfolder(base), mkdir(base); end
[~,unique]=fileparts(tempname(base)); destination=fullfile(base,[tag '_' unique]);
fprintf('Recovery evidence: %s\n',destination);
end
