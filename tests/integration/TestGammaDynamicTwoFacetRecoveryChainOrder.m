classdef TestGammaDynamicTwoFacetRecoveryChainOrder < PsyRATTestBase
    % Live check (CmdStan) that the recovery helper and production read the
    % same chains in the same order, and an agreement check between the
    % helper's DESCRIPTIVE policy rows and the production gate's rows for the
    % quantities both hold. The helper's rows decide nothing (only the gate
    % decides, through report.sampling_ok); this test shows that where the
    % two describe the same printed quantity they rest on the same
    % per-chain arrays and report the same diagnostics and criteria.
    %
    % WHY IT MATTERS. Every diagnostic of the adopted policy (R-hat, bulk and
    % tail ESS, the chain-aware MCSE of the mean, the endpoint indicator ESS)
    % depends on which draw belongs to which chain and on the iteration order
    % within a chain (R4_SPEC_CONSOLIDATED.md, section 3.2, "Estimators").
    % The helper reads the chain CSV files itself (localReadChains, exposed
    % as readChains); production stores pooled, permuted draws and restores
    % the order with its verified index (psyrat_gamma_difftrt_chainorder_field).
    % Design note, Unit 7: "the helper's chain-file reading and the
    % production index give the same per-chain arrays, so helper and
    % production gate agree row for row on one fit." (Since revision 2 the
    % helper's rows are descriptive; the row-for-row comparison is an
    % agreement check, not a comparison of two decisions.)
    %
    % WHAT IS CHECKED, on one fit of the helper's 'pilot' configuration
    % (analysis 15, 32 participants, 8 occasions, 4 chains of 250 warmup and
    % 250 sampling iterations; at most four CmdStan processes):
    %   1. every stored parameter field the helper reads equals, element for
    %      element and exactly, the helper's array cut into iterations by
    %      chains; a swap of two chains is not equal (the check has power);
    %   2. for every variance-table row that maps to a helper quantity, and
    %      for the directly gated person-block correlations, the helper's
    %      descriptive policy row (which decides nothing; only the gate
    %      decides) and the production gate's row have the same class,
    %      the same diagnostics within floating-point tolerance, and the same
    %      outcome for every criterion that applies in both;
    %   3. the helper's sampler record (psyrat_nuts_diag on the chain files)
    %      equals the gate's sampler record (psyrat_nuts_diag on the captured
    %      arrays).
    % It judges nothing about the pilot fit's adequacy: a pilot is never an
    % acceptance run, and its quantities may fail the policy. Only agreement
    % is asserted.
    %
    % TOLERANCES. Hyperparameter rows are the same doubles on both sides (the
    % same CSV text read by two parsers), so their numbers are compared
    % exactly. Variance-component rows are computed by independent code on
    % each side (the helper's support-union algebra; production's
    % calculators), which the helper already requires to agree within 1e-9
    % relative error per draw (8.9e-16 in the first live run). Their mean,
    % SD, ESS, MCSE, k and endpoint ESS are compared at relative tolerance
    % 1e-8 with absolute floor 1e-12. Their R-HAT is NOT compared that way:
    % the folded part of the rank-normalized split R-hat depends on how
    % rounding orders the two middle draws after folding about the median,
    % so two computations of one quantity that agree to rounding can report
    % R-hat values differing by up to about 1e-4 at 1,000 draws (the first
    % live run, u07-live-a: nine rows, 4e-6 to 1.3e-4; synthetic
    % demonstration in TestGammaDynamicTwoFacetRecoveryPolicy). Each side's
    % R-hat must instead equal, within 1e-8, one of the three values that the
    % three tie states give for the helper's own draws (PsyRATRhatTieStates),
    % the rule the audit of existing fits adopted. That rule holds for the
    % GATE side. The HELPER side computes its R-hat from the draws this test
    % rebuilds, so it must equal the NATIVE tie state of those draws (Sol
    % u07-1): "one of three" would hide a change in the helper's tie
    % handling. The criterion outcomes, c_rhat included, are still required
    % equal; one could in principle differ only for a value within that
    % distance of its threshold, and such a disagreement is reported with
    % both numbers.
    %
    % DEPENDENCIES AND EVIDENCE, ONCE ASKED (next paragraph). CmdStan, the
    % bundled MatlabStan and MatlabProcessManager are then ASSUMED: on a
    % machine without them the class is filtered (Incomplete), never failed.
    % When the class is asked to run and they are present,
    % PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR must name a durable folder outside the
    % temporary folder (tempdir, or /tmp on macOS and Linux); it is created if
    % it does not exist. Without it the class FAILS in its setup, before the
    % fit: the evidence of a live fit is never left in a temporary folder.
    %
    % RUNS ONLY WHEN ASKED. runFeatureValidationSuite selects every class in
    % tests/integration, so before everything above the class setup ASSUMES
    % that PSYRAT_GAMMA_DYNAMIC_RECOVERY_CHAIN_ORDER_RUN is '1'. Without it
    % the test is reported as not run (Incomplete), never as passed or
    % failed, with or without CmdStan (the pattern of
    % TestGammaDifftrtSensitivityRefit and TestGammaDifftrtRenewalBattery).
    % The dependency and evidence rules above apply once it is set. From the
    % repository root, in MATLAB:
    %     setenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_CHAIN_ORDER_RUN','1');
    %     setenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR','<durable folder>');
    %     [ok,r] = runAllUnitTests('Select','TestGammaDynamicTwoFacetRecoveryChainOrder','Verbose',true);
    %     setenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_CHAIN_ORDER_RUN','');

    methods (TestClassSetup)
        function requireDependencies(testCase)
            % OPT IN FIRST: the first statement of this one setup method,
            % because MATLAB does not order several class setup methods.
            testCase.assumeEqual(getenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_CHAIN_ORDER_RUN'),'1', ...
                ['The live chain-order check runs only when asked: set ' ...
                'PSYRAT_GAMMA_DYNAMIC_RECOVERY_CHAIN_ORDER_RUN to 1 (class header).']);
            p=PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            % Assumed, not asserted: a machine without CmdStan filters the
            % class (runFeatureValidationSuite, its guard after the run).
            testCase.assumeTrue(isfolder(p.cmdstan)&&isfolder(p.matlabstan)&&isfolder(p.mpm), ...
                'Live recovery requires CmdStan, bundled MatlabStan, and MatlabProcessManager.');
            % The evidence folder, once the class runs: required and durable.
            % Checked here, before any fit, so that a missing folder costs
            % nothing, and after the assumption in the same method, so that
            % a machine without CmdStan is filtered before it is asked for a
            % folder (MATLAB does not order several class setup methods).
            base=getenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR');
            testCase.assertNotEmpty(base,['Set PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR to a durable ' ...
                'folder for the evidence of this live fit (class header).']);
            testCase.assertFalse(localInsideTemporaryFolder(base), ...
                ['PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR is inside the temporary folder; ' ...
                'the evidence must be durable.']);
            addpath(genpath(p.matlabstan)); addpath(genpath(p.mpm));
            setenv('PSYRAT_TEST_CMDSTAN_PATH',p.cmdstan); setenv('STAN_HOME',p.cmdstan);
        end
    end

    methods (Test)
        function testHelperAndProductionShareChainsAndDescriptiveRowsAgree(testCase)
            c=PsyRATGammaDynamicTwoFacetRecovery.configuration('pilot',false);
            destination=localDestination('chain_order_pilot');
            [rel,~,report]=PsyRATGammaDynamicTwoFacetRecovery.run(c,destination);
            testCase.assertEqual(rel.analysis,'ic_diff_dynrel_trt');

            % ---- 1. Per-chain arrays -------------------------------------
            [raw,~,~,niter,nchains]=PsyRATGammaDynamicTwoFacetRecovery.readChains( ...
                fullfile(destination,'cmdstan'),c);
            index=rel.out.draw_index{1};
            testCase.assertTrue(isequal(index.available,true)&&isequal(index.verified,true), ...
                sprintf('Production draw index unavailable: %s',index.reason));
            testCase.assertEqual([double(index.niter) double(index.nchains)],[niter nchains], ...
                'Helper and production disagree on chain length or chain count.');
            fields=fieldnames(raw);
            for k=1:numel(fields)
                f=fields{k};
                a=raw.(f); sz=size(a);
                mine=reshape(a,[niter nchains sz(2:end)]);
                if strcmp(f,'cor_p') && ~isfield(rel.out,'cor_p')
                    % Production keeps the person correlation inside cor_id
                    % (the helper's own extraction makes the same substitution).
                    [x,ok,why]=psyrat_gamma_difftrt_chainorder_field(rel.out,'cor_id',1);
                    testCase.assertTrue(ok,sprintf('chainorder_field(cor_id): %s',why));
                    theirs=x(:,:,1,2);
                else
                    [theirs,ok,why]=psyrat_gamma_difftrt_chainorder_field(rel.out,f,1);
                    testCase.assertTrue(ok,sprintf('chainorder_field(%s): %s',f,why));
                end
                testCase.verifyEqual(size(theirs),size(mine),['Shape differs: ' f]);
                if isequal(size(theirs),size(mine))
                    difference=max(abs(theirs(:)-mine(:))./max(1,abs(mine(:))));
                    testCase.verifyTrue(isequal(theirs,mine),sprintf(['Per-chain arrays differ ' ...
                        'for %s (largest scaled difference %.3g).'],f,difference));
                end
            end
            % Power: exchanging two chains of b is visible to the comparison.
            [b,~,~]=psyrat_gamma_difftrt_chainorder_field(rel.out,'b',1);
            swapped=b(:,[2 1 3:end],:);
            testCase.verifyFalse(isequal(swapped,reshape(raw.b,[niter nchains 2])), ...
                'A chain swap must not compare equal.');

            % ---- 2. Row-for-row agreement with the production gate --------
            G=report.gate; st=G.strata(1); Q=st.quantities;
            target=st.resolved.surface_target;
            inv=report.display_inventory;
            pick=strcmp(inv.display_kind,'variance_table')&strcmp(inv.surface_target,target);
            pairs=[strcat('varcomp.',inv.symbol(pick)) inv.quantity(pick)];
            pairs=[pairs; {'hyper.cor_id[1,4]','cor_id_1_4';'hyper.cor_id[2,3]','cor_id_2_3'; ...
                'hyper.cor_id[3,4]','cor_id_3_4'}];
            testCase.assertGreaterThan(size(pairs,1),60,'Too few rows to compare.');
            D=report.diagnostics;
            hyper=strncmp(pairs(:,1),'hyper.',6)|ismember(pairs(:,2),localHyperQuantities());
            % Inputs of the helper's component algebra, built exactly as audit
            % builds them, for reconstructing the helper's derived draws.
            sd=cat(2,reshape(raw.sd_id(:,1:2),[],1,2),reshape(raw.sd_occ,[],1,2), ...
                reshape(raw.sd_trl,[],1,2),reshape(raw.sd_oid,[],1,2), ...
                reshape(raw.sd_tid,[],1,2),reshape(raw.sd_to,[],1,2));
            cross=cat(2,raw.cor_p,raw.cor_o,raw.cor_t,raw.cor_po,raw.cor_pt,raw.cor_ot).*sd(:,:,1).*sd(:,:,2);
            stateRows={};
            for k=1:size(pairs,1)
                g=Q(strcmp(Q.name,pairs{k,1}),:);
                h=D(strcmp(D.quantity,pairs{k,2}),:);
                testCase.assertEqual([height(g) height(h)],[1 1], ...
                    sprintf('Row not found once on each side: %s / %s',pairs{k,1},pairs{k,2}));
                label=sprintf('%s / %s',pairs{k,1},pairs{k,2});
                testCase.verifyEqual(h.policy_class{1},g.class{1},['Class differs: ' label]);
                for f={'mean','sd','ess_bulk','ess_tail','ess_mean','mcse_mean'}
                    if hyper(k)
                        testCase.verifyEqual(h.(['policy_' f{1}]),g.(f{1}),[f{1} ': ' label]);
                    else
                        testCase.verifyEqual(h.(['policy_' f{1}]),g.(f{1}), ...
                            'RelTol',1e-8,'AbsTol',1e-12,[f{1} ': ' label]);
                    end
                end
                % R-HAT. Hyperparameter rows are the same doubles on both
                % sides, so R-hat must agree exactly. A derived row is
                % computed by independent code on each side and agrees only
                % to rounding; its folded R-hat then depends on how rounding
                % orders the two middle draws after folding, and R-hat is
                % defined only up to three tie states (PsyRATRhatTieStates;
                % shown on synthetic arrays by
                % TestGammaDynamicTwoFacetRecoveryPolicy.testRhatOfRoundingEquivalentDrawsIsOneOfThreeTieStates).
                % Rule, as in the audit of existing fits: each side's R-hat
                % must equal, within 1e-8 relative, one of the three values
                % computed from the helper's own draws, rebuilt here with its
                % public algebra. The criterion outcome c_rhat is still
                % required equal below.
                if hyper(k)
                    testCase.verifyEqual(h.policy_rhat,g.rhat,['rhat: ' label]);
                else
                    xk=localHelperDraws(pairs{k,2},raw,sd,cross);
                    testCase.assertNotEmpty(xk,['No reconstruction for ' pairs{k,2}]);
                    % The reconstruction is the helper's quantity: same mean.
                    testCase.verifyEqual(mean(xk),h.policy_mean,'RelTol',1e-12,'AbsTol',1e-14, ...
                        ['Reconstructed draws are not the helper''s: ' label]);
                    S=PsyRATRhatTieStates.compute(reshape(xk,niter,nchains));
                    if S.available
                        % HELPER SIDE: its R-hat comes from the draws that xk
                        % rebuilds, so it must be xk's NATIVE tie state, the
                        % one value those draws give (rhat_native). Accepting
                        % any of the three would hide a change in how the
                        % helper's side handles the tie (Sol u07-1).
                        % RISK, STATED: this holds only if xk is BIT-IDENTICAL
                        % to the helper's own draws. The mean check above
                        % (relative 1e-12) does not prove that; if the two
                        % differ in the last place, the native state can
                        % differ and this check fails although nothing is
                        % wrong. A failure here must first be read against
                        % that possibility. The GATE side is computed by
                        % independent code and keeps the three-state rule.
                        Sn=S; Sn.rhat_states=S.rhat_native;
                        [okh,dh]=PsyRATRhatTieStates.isOneOf(h.policy_rhat,Sn,1e-8);
                        [okg,dg]=PsyRATRhatTieStates.isOneOf(g.rhat,S,1e-8);
                        testCase.verifyTrue(okh,sprintf(['rhat (helper) is not the native tie ' ...
                            'state of its own draws (relative distance %.3g; native %s): %s'], ...
                            dh,S.native,label));
                        testCase.verifyTrue(okg,sprintf(['rhat (gate) is not one of the three ' ...
                            'tie states (nearest at relative %.3g): %s'],dg,label));
                        if h.policy_rhat~=g.rhat
                            stateRows{end+1}=sprintf('%s: helper %.15g, gate %.15g, bulk %.15g, folded states [%.15g %.15g %.15g]', ...
                                label,h.policy_rhat,g.rhat,S.bulk,S.folded_states); %#ok<AGROW>
                        end
                    else
                        testCase.verifyEqual(h.policy_rhat,g.rhat,'RelTol',1e-8,'AbsTol',1e-12, ...
                            ['rhat (middle pair not isolated, compared directly): ' label]);
                    end
                end
                if strcmp(g.class{1},'positive')
                    testCase.verifyEqual(h.policy_khat,g.khat,'RelTol',1e-8,'AbsTol',1e-12,['khat: ' label]);
                end
                for f={'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_abs','c_mcse_rel_mean', ...
                        'c_mcse_rel_sd','c_khat'}
                    testCase.verifyEqual(h.(f{1}){1},g.(f{1}){1},sprintf('%s: %s',f{1},label));
                end
                % The endpoint rule: the gate applies it only where an
                % interval is printed; the helper applies it to every target.
                ends={'lower','upper'};
                printed=[g.printed_lower g.printed_upper];
                for j=1:2
                    if printed(j)
                        e=ends{j};
                        testCase.verifyEqual(h.(['policy_ess_' e]),g.(['ess_' e]), ...
                            'RelTol',1e-8,'AbsTol',1e-12,['ess_' e ': ' label]);
                        testCase.verifyEqual(h.(['c_ess_' e]){1},g.(['c_ess_' e]){1},['c_ess_' e ': ' label]);
                    end
                end
                % The gate has three outcomes for a gated row since policy
                % version 4: 'passed', 'failed', and 'mean_not_certified'
                % (every criterion met but the tail-k rule; owner ruling 1
                % of 2026-11-20). The helper's descriptive row still counts
                % an unmet tail-k rule as a row failure, so for all three
                % outcomes policy_row_ok is true exactly when the gate says
                % 'passed'. Before this line named the third outcome, a
                % marked row was skipped here without a word.
                if all(printed) && ismember(g.outcome{1},{'passed','failed','mean_not_certified'})
                    testCase.verifyEqual(h.policy_row_ok,strcmp(g.outcome{1},'passed'),['Outcome: ' label]);
                end
                % A MARKED ROW IS STILL CHECKED FOR WHAT REMAINS CERTIFIED.
                % Its mean is not certified; everything else about it is.
                % So the helper, which computed the same diagnostics on its
                % own, must find nothing unmet but the tail-k rule (its only
                % reason is the gate's mark), the row must be of the
                % positive class, and the gate must give it no failure
                % reason.
                if all(printed) && strcmp(g.outcome{1},'mean_not_certified')
                    testCase.verifyEqual(g.class{1},'positive',['Marked row, class: ' label]);
                    testCase.verifyEmpty(g.reason{1},['Marked row, failure reason: ' label]);
                    testCase.verifyTrue(any(strcmp(g.not_certified{1},{'khat_high','khat_unavailable'})), ...
                        ['Marked row, mark: ' label]);
                    testCase.verifyEqual(h.policy_reason{1},g.not_certified{1}, ...
                        ['Marked row, the helper finds only the tail-k rule unmet: ' label]);
                    for f={'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_rel_mean','c_mcse_rel_sd', ...
                            'c_ess_lower','c_ess_upper'}
                        testCase.verifyEqual(g.(f{1}){1},'passed', ...
                            sprintf('Marked row, %s must be met: %s',f{1},label));
                    end
                end
            end
            testCase.log(matlab.unittest.Verbosity.Terse,sprintf( ...
                'Derived rows whose two R-hat values sit in different tie states (%d):\n%s', ...
                numel(stateRows),strjoin(stateRows,newline)));

            % ---- 3. Sampler diagnostics ----------------------------------
            S=st.sampler;
            testCase.verifyEqual(report.sampler.n_divergent_total,S.n_divergent_total);
            testCase.verifyEqual(report.sampler.n_max_depth_total,S.n_max_depth_total);
            testCase.verifyEqual(report.sampler.ebfmi,S.ebfmi,'RelTol',1e-12);
            testCase.verifyEqual({report.sampler.c_divergent,report.sampler.c_treedepth, ...
                report.sampler.c_ebfmi},{S.c_divergent,S.c_treedepth,S.c_ebfmi});
        end
    end
end

function names=localHyperQuantities()
% Helper quantities that are sampled hyperparameters read straight from the
% chain files (the same doubles as production's stored draws). The derived
% scale sigma_event*_at0 = exp(b_sigma) is computed on both sides and is
% compared with the floating-point tolerance instead.
names={};
for f={'sd_id','sd_occ','sd_trl','sd_oid','sd_tid','sd_to','b','b_sigma','b_dim','b_sigma_dim'}
    for k=1:6, names{end+1}=sprintf('%s_%d',f{1},k); end %#ok<AGROW>
end
names=[names {'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot', ...
    'cor_id_1_3','cor_id_1_4','cor_id_2_3','cor_id_2_4','cor_id_3_4'}];
end

function x=localHelperDraws(label,raw,sd,cross)
% The helper's draws of one derived quantity at moderator zero, rebuilt with
% its public algebra (PsyRATGammaDynamicTwoFacetRecovery.components) from
% the same inputs and in the same expressions as audit. At zero the
% moderator terms add exactly zero, so the location and log-scale intercepts
% are raw.b and raw.b_sigma. '_typical' labels use a zero person-scale SD.
% Returns [] for a label this mapping does not cover.
x=[];
tok=regexp(label,'^sigma_event([12])_at0$','tokens','once');
if ~isempty(tok), x=exp(raw.b_sigma(:,str2double(tok{1}))); return; end
tok=regexp(label,'^(z\+0|z1\+0_z2\+0)(_typical)?_(.+)$','tokens','once');
if isempty(tok), return; end
scale=raw.sd_id(:,3:4);
if ~isempty(tok{2}), scale=zeros(size(scale)); end
r=PsyRATGammaDynamicTwoFacetRecovery.components(raw.b,sd,cross,raw.b_sigma,scale);
support={'P','O','T','PO','PT','OT','POT'}; rest=tok{3};
m=regexp(rest,'^(P|O|T|PO|PT|OT|POT)_event([12])$','tokens','once');
if ~isempty(m), x=r.variance(:,strcmp(support,m{1}),str2double(m{2})); return; end
m=regexp(rest,'^(P|O|T|PO|PT|OT|POT)_covariance$','tokens','once');
if ~isempty(m), x=r.covariance(:,strcmp(support,m{1})); return; end
m=regexp(rest,'^(P|O|T|PO|PT|OT|POT)_contrast_variance$','tokens','once');
if ~isempty(m)
    j=strcmp(support,m{1});
    x=r.variance(:,j,1)+r.variance(:,j,2)-2*r.covariance(:,j); return
end
m=regexp(rest,'^(observation|residual)_event([12])$','tokens','once');
if ~isempty(m), x=r.(m{1})(:,str2double(m{2})); return; end
if strcmp(rest,'residual_contrast_variance'), x=sum(r.residual,2)-2*r.covariance(:,7); end
end

function destination=localDestination(tag)
% The class setup has required PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR and checked
% that it is outside the temporary folder; there is no tempdir default.
base=getenv('PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR');
assert(~isempty(base),'recovery:evidenceFolder', ...
    'PSYRAT_GAMMA_DYNAMIC_RECOVERY_DIR is not set (class header).');
if ~isfolder(base), mkdir(base); end
[~,unique]=fileparts(tempname(base)); destination=fullfile(base,[tag '_' unique]);
fprintf('Recovery evidence: %s\n',destination);
end

function tf=localInsideTemporaryFolder(folder)
% True when FOLDER is, or lies inside, MATLAB's tempdir or (on macOS and
% Linux) /tmp. Paths are compared after resolving symbolic links (on macOS
% /tmp and /var are links into /private), each with a trailing separator so
% that a sibling such as /tmpdata is not read as inside /tmp. A folder that
% does not exist yet is resolved as far as it can be.
canon=@(f) [char(java.io.File(char(f)).getCanonicalPath()) filesep];
roots={tempdir};
if isunix, roots{end+1}='/tmp'; end
here=canon(folder);
tf=false;
for k=1:numel(roots)
    if isfolder(roots{k}) && startsWith(here,canon(roots{k}))
        tf=true;
    end
end
end
