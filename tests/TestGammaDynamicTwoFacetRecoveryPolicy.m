classdef TestGammaDynamicTwoFacetRecoveryPolicy < PsyRATTestBase
    % Deterministic checks (no CmdStan) of the recovery helper
    % PsyRATGammaDynamicTwoFacetRecovery under the adopted policy.
    %
    % WHAT DECIDES AND WHAT DESCRIBES. In the helper, report.sampling_ok =
    % samplingDecision(report.sampler, report.gate_passed): the helper's
    % Part 1 reading and the production gate (psyrat_gamma_difftrt_gate),
    % which alone decides the precision of reported quantities. The helper
    % also writes, for each of its own recovery targets, a DESCRIPTIVE
    % policy row (policy_*, c_*, policy_row_ok): the rules of section 3.2
    % applied as if every target's 95% interval were printed. The helper's
    % target list is wider than the gated set, so these rows describe
    % precision and decide nothing. The row-level tests below check those
    % descriptive rows against the kernel plus the policy's numbers.
    % testSamplingDecisionTruthTable tests the decision function itself;
    % testAuditWiresTheDecisionsWithoutTheRows is a text check that audit
    % calls it and that no decision statement reads the rows. The earlier
    % rules are kept only as recorded history.
    %
    % THE AUTHORITY. R4_SPEC_CONSOLIDATED.md (revision of 2026-11-19):
    %   section 3.1, "Further requirements", first bullet: the recovery
    %     helper uses the policy of section 3.2; the 2% rule, the stage-5 5%
    %     rule and the median-centered standardized error stay only as
    %     recorded history under explicit legacy names;
    %   section 3.2, "The gate": Part 1 (R-hat below 1.01, bulk and tail ESS
    %     of at least 400) for every quantity, and Part 2 by class: bounded
    %     (absolute MCSE at most 0.005), positive (MCSE at most 5% of the
    %     mean and of the SD, indicator ESS of at least 1,000 at each
    %     endpoint, right-tail k below 0.5), signed (MCSE at most 5% of the
    %     SD, endpoint indicator ESS of at least 1,000; no relative-to-mean
    %     rule and no tail rule, Ruling 1 of 2026-11-19).
    % The numbers themselves are read from psyrat_gamma_difftrt_policy here,
    % exactly as the helper reads them; none is retyped.
    %
    % WHERE THE DRAWS COME FROM. tests/fixtures/mc_precision/ (the reference
    % fixtures of tests/TestMcmcPrecision.m, whose properties are pinned
    % there against R package posterior 1.6.0), plus one lognormal array from
    % a private, seeded RandStream. The global random stream is not used.
    %
    % WHAT THE EXPECTED DECISIONS ARE. For each quantity the test calls
    % psyrat_mcmc_precision itself, with the 95% endpoints as thresholds,
    % and applies the policy's numbers in its own code (localExpected). The
    % helper's descriptive policy columns must equal that. localExpected
    % encodes the same all-endpoints-printed reading as the helper's rows, so
    % these tests show that the rows apply the policy's numbers, not that the
    % rows match the gated set (they do not, by design). Separately, the helper's
    % legacy columns must equal a verbatim copy of the pre-Unit-7 helper
    % code (localLegacyOracle), so the recorded history is unchanged.
    %
    % WHAT A PASS DOES NOT SHOW. That the helper reads chain files in the
    % order production stores them, or that it agrees with the production
    % gate on a real fit. Those need a live fit:
    % tests/integration/TestGammaDynamicTwoFacetRecoveryChainOrder.m.

    methods (Test)

        function testDescriptiveRowsEqualKernelPlusPolicy(t)
            % Every descriptive row of both fixture groups, every criterion,
            % and the numbers the criteria rest on.
            P=psyrat_gamma_difftrt_policy();
            for group={localGroupA(t),localGroupB(t)}
                g=group{1};
                [diag,~]=localRun(g);
                % Non-vacuous: the stated number of rows was assessed by the
                % kernel (in group A the stuck chain is refused).
                t.assertEqual(height(diag),numel(g.labels));
                t.assertEqual(nnz(~strcmp(diag.policy_kernel_status,'unavailable')),g.assessed, ...
                    'Unexpected number of assessed rows.');
                for k=1:numel(g.labels)
                    e=localExpected(g.arrays{k},g.classes{k},P);
                    row=diag(k,:);
                    t.verifyEqual(row.policy_class{1},g.classes{k},g.labels{k});
                    for f={'rhat','ess_bulk','ess_tail','ess_mean','mcse_mean','mean','sd','khat'}
                        t.verifyTrue(isequaln(row.(['policy_' f{1}]),e.d.(f{1})), ...
                            sprintf('%s: policy_%s differs from the kernel.',g.labels{k},f{1}));
                    end
                    t.verifyTrue(isequaln([row.policy_thr_lower row.policy_thr_upper],e.thr), ...
                        sprintf('%s: endpoints are not the 95%% quantiles.',g.labels{k}));
                    t.verifyTrue(isequaln([row.policy_ess_lower row.policy_ess_upper],e.d.ess_at), ...
                        sprintf('%s: endpoint ESS differs from the kernel.',g.labels{k}));
                    for c=localCriteria()
                        t.verifyEqual(row.(c{1}){1},e.(c{1}), ...
                            sprintf('%s: %s differs from kernel plus policy.',g.labels{k},c{1}));
                    end
                    t.verifyEqual(row.policy_row_ok,e.ok,sprintf('%s: policy_row_ok.',g.labels{k}));
                end
            end
        end

        function testHeavyRightTailFailsThroughMeanRuleAndKNotRhat(t)
            % 4,000 independent Pareto draws (shape 1.25): R-hat near 1 and
            % bulk ESS above 2,000 (TestMcmcPrecision pins both), but the
            % mean is dominated by a few draws. As a positive quantity it must
            % fail through the relative-to-mean rule and the tail k, and
            % through nothing in Part 1.
            g=localGroupB(t); [diag,~]=localRun(g);
            row=diag(strcmp(diag.quantity,'z+0_T_event1'),:);
            t.assertEqual(height(row),1);
            t.verifyEqual(row.policy_class{1},'positive');
            t.verifyEqual(row.c_rhat{1},'passed','R-hat must not be what fails the heavy tail.');
            t.verifyEqual(row.c_ess_bulk{1},'passed');
            t.verifyEqual(row.c_ess_tail{1},'passed');
            t.verifyEqual(row.c_mcse_rel_sd{1},'passed', ...
                'The SD rule is inflated by the same draws and does not catch it.');
            t.verifyEqual(row.c_mcse_rel_mean{1},'failed');
            t.verifyEqual(row.c_khat{1},'failed');
            t.verifyEqual(row.policy_reason{1},'mcse_rel_mean_high;khat_high');
            t.verifyFalse(row.policy_row_ok);
        end

        function testUnavailableDiagnosticIsAFailureNeverAPass(t)
            % (1) Poisson draws: heavy ties in the right tail make the tail k
            % unavailable (NaN). A rule written as a failure test, k >= 0.5,
            % is false for NaN and would pass the quantity; the helper's rule
            % is written in the positive form and must fail it.
            g=localGroupA(t); [diag,~]=localRun(g);
            row=diag(strcmp(diag.quantity,'sd_occ_1'),:);
            t.assertEqual(height(row),1);
            t.assertTrue(isnan(row.policy_khat),'Precondition: k is unavailable for the tied fixture.');
            t.verifyFalse(row.policy_khat>=.5,'The negative form would have let this pass.');
            t.verifyEqual(row.c_khat{1},'unavailable');
            t.verifyTrue(contains(row.policy_reason{1},'khat_unavailable'));
            t.verifyFalse(row.policy_row_ok);
            % (2) A chain stuck at one value: the kernel refuses ('constant_chain')
            % and every diagnostic is NaN; the quantity fails with that cause.
            row=diag(strcmp(diag.quantity,'b_1'),:);
            t.assertEqual(height(row),1);
            t.verifyEqual(row.policy_kernel_status{1},'unavailable');
            t.verifyEqual(row.policy_reason{1},'constant_chain');
            t.verifyFalse(row.policy_row_ok);
            % (3) No row passes with any criterion unavailable. Non-vacuous:
            % exactly the two rows above have an unavailable criterion.
            crit=localCriteria(); hasUnavailable=false(height(diag),1);
            for k=1:height(diag)
                states=cellfun(@(c)diag.(c){k},crit,'UniformOutput',false);
                hasUnavailable(k)=any(strcmp(states,'unavailable'));
                if hasUnavailable(k)
                    t.verifyFalse(diag.policy_row_ok(k),diag.quantity{k});
                end
            end
            t.verifyEqual(sort(diag.quantity(hasUnavailable)),sort({'b_1';'sd_occ_1'}));
        end

        function testAllZeroPositiveScaleIsRecordedAsFailingNotRaised(t)
            % Sol u07-2. A positive-scale target whose draws are all exactly
            % zero is valid support for a scale (no draw is negative), but the
            % legacy assertion also required a positive MEAN, so it raised
            % before the descriptive policy row was formed and the audit
            % stopped. It must reach the kernel and be RECORDED as failing:
            % constant draws, which no model contract names
            % ('constant_not_in_contract'), and the legacy precision columns
            % false (a relative precision of an all-zero mean is undefined).
            % A NEGATIVE draw is still invalid support for a scale and must
            % still raise. 500 iterations by 4 chains, as fixture group A.
            niter=500; nchains=4;
            x=zeros(niter*nchains,1);
            [diag,rec]=PsyRATGammaDynamicTwoFacetRecovery.quantityReports(x,{'sd_id_1'},1,niter,nchains,struct());
            t.assertEqual(height(diag),1);
            t.verifyEqual(diag.quantity_type{1},'positive_scale','Precondition: a positive scale.');
            t.verifyEqual(diag.policy_class{1},'positive');
            t.verifyEqual(diag.policy_mean,0);
            t.verifyEqual(diag.policy_kernel_status{1},'unavailable');
            t.verifyEqual(diag.policy_reason{1},'constant_not_in_contract');
            t.verifyNotEqual(diag.c_rhat{1},'passed');
            t.verifyFalse(diag.policy_row_ok);
            t.verifyFalse(diag.legacy_point_precision_ok);
            t.verifyFalse(diag.legacy_rule2pct_ok);
            t.verifyEqual(height(rec),1);
            % negative support still raises
            x(7)=-1e-3;
            t.verifyError(@() PsyRATGammaDynamicTwoFacetRecovery.quantityReports( ...
                x,{'sd_id_1'},1,niter,nchains,struct()),'recovery:precision_type');
        end

        function testRelativeRuleOnlyForPositiveAndTailRuleOnlyForPositive(t)
            % The same heavy-tailed draws under the three classes. Signed
            % (a covariance) and bounded (rescaled into [0,1] as a
            % coefficient) take no relative-to-mean rule and no tail rule
            % (section 3.2, lines 400-403 and 422-426; Ruling 1), so the
            % draws that fail as a positive quantity pass as the other two.
            g=localGroupB(t); [diag,~]=localRun(g);
            signed=diag(strcmp(diag.quantity,'z+0_T_covariance'),:);
            bounded=diag(strcmp(diag.quantity,'z+0_D_kind2'),:);
            t.assertEqual([height(signed) height(bounded)],[1 1]);
            t.verifyEqual(signed.policy_class{1},'signed');
            t.verifyEqual(bounded.policy_class{1},'bounded');
            for row={signed,bounded}
                r=row{1};
                t.verifyEqual(r.c_mcse_rel_mean{1},'not_applicable');
                t.verifyEqual(r.c_khat{1},'not_applicable');
                t.verifyTrue(isnan(r.policy_khat),'No tail k is requested outside the positive class.');
            end
            t.verifyEqual(bounded.c_mcse_rel_sd{1},'not_applicable');
            t.verifyEqual(bounded.c_ess_lower{1},'not_applicable');
            t.verifyEqual(bounded.c_ess_upper{1},'not_applicable');
            t.verifyEqual(bounded.c_mcse_abs{1},'passed');
            t.verifyTrue(signed.policy_row_ok,'Heavy-tailed signed draws pass the signed rule.');
            t.verifyTrue(bounded.policy_row_ok,'Heavy-tailed bounded draws pass the bounded rule.');
            % A signed slope whose mean is near zero: its MCSE is many times
            % 5% of |mean|, which a relative rule would fail, and it passes.
            a=localGroupA(t); [diagA,~]=localRun(a);
            slope=diagA(strcmp(diagA.quantity,'b_dim_1'),:);
            t.assertEqual(height(slope),1);
            t.assertGreaterThan(slope.policy_mcse_mean,.05*abs(slope.policy_mean), ...
                'Precondition: a relative-to-mean rule would fail this slope.');
            t.verifyEqual(slope.c_mcse_rel_mean{1},'not_applicable');
            t.verifyTrue(slope.policy_row_ok);
        end

        function testThresholdsAreReadFromThePolicy(t)
            % The helper holds no threshold of its own: changing any number
            % of the policy that the descriptive rows use, through the test
            % seam, changes the rows, and only for the class that number
            % belongs to.
            g=localGroupA(t); [base,~]=localRun(g);
            ix=strcmp(base.quantity,'z+0_O_event1');
            t.assertTrue(base.policy_row_ok(ix),'Precondition: the light-tailed positive row passes.');
            P=psyrat_gamma_difftrt_policy();
            P.gate.positive.mcse_rel_mean_max=1e-6;
            [d1,~]=localRun(g,struct(),P);
            t.verifyEqual(d1.c_mcse_rel_mean{ix},'failed');
            % Rows the kernel assessed, by class. The counts make every
            % "all rows" check below non-vacuous.
            ran=~strcmp(base.policy_kernel_status,'unavailable');
            isPos=ran&strcmp(base.policy_class,'positive');
            isSig=ran&strcmp(base.policy_class,'signed');
            t.assertEqual([nnz(ran) nnz(isPos) nnz(isSig)],[5 3 1], ...
                'Precondition: 5 assessed rows, 3 positive and 1 signed.');
            % Part 1 numbers.
            P=psyrat_gamma_difftrt_policy(); P.gate.rhat_max=.5;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_rhat(ran),'failed')),'rhat_max');
            P=psyrat_gamma_difftrt_policy(); P.gate.ess_bulk_min=1e9;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_ess_bulk(ran),'failed')),'ess_bulk_min');
            t.verifyTrue(all(strcmp(d.c_ess_tail(ran),base.c_ess_tail(ran))),'ess_bulk_min moved ess_tail');
            P=psyrat_gamma_difftrt_policy(); P.gate.ess_tail_min=1e9;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_ess_tail(ran),'failed')),'ess_tail_min');
            t.verifyTrue(all(strcmp(d.c_ess_bulk(ran),base.c_ess_bulk(ran))),'ess_tail_min moved ess_bulk');
            % Bounded.
            P=psyrat_gamma_difftrt_policy(); P.gate.bounded.mcse_abs_max=0;
            [d,~]=localRun(g,struct(),P);
            t.verifyEqual(d.c_mcse_abs{strcmp(d.quantity,'z+0_G_kind1')},'failed');
            % The SD rule: each class reads its own number.
            P=psyrat_gamma_difftrt_policy(); P.gate.positive.mcse_rel_sd_max=0;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_mcse_rel_sd(isPos),'failed')),'positive.mcse_rel_sd_max');
            t.verifyTrue(all(strcmp(d.c_mcse_rel_sd(isSig),base.c_mcse_rel_sd(isSig))), ...
                'positive.mcse_rel_sd_max moved a signed row');
            P=psyrat_gamma_difftrt_policy(); P.gate.signed.mcse_rel_sd_max=0;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_mcse_rel_sd(isSig),'failed')),'signed.mcse_rel_sd_max');
            t.verifyTrue(all(strcmp(d.c_mcse_rel_sd(isPos),base.c_mcse_rel_sd(isPos))), ...
                'signed.mcse_rel_sd_max moved a positive row');
            % The endpoint rule: each class reads its own number.
            P=psyrat_gamma_difftrt_policy(); P.gate.positive.ess_endpoint_min=1e9;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_ess_lower(isPos),'failed')&strcmp(d.c_ess_upper(isPos),'failed')), ...
                'positive.ess_endpoint_min');
            t.verifyTrue(all(strcmp(d.c_ess_lower(isSig),base.c_ess_lower(isSig))), ...
                'positive.ess_endpoint_min moved a signed row');
            P=psyrat_gamma_difftrt_policy(); P.gate.signed.ess_endpoint_min=1e9;
            [d,~]=localRun(g,struct(),P);
            t.verifyTrue(all(strcmp(d.c_ess_lower(isSig),'failed')&strcmp(d.c_ess_upper(isSig),'failed')), ...
                'signed.ess_endpoint_min');
            t.verifyTrue(all(strcmp(d.c_ess_lower(isPos),base.c_ess_lower(isPos))), ...
                'signed.ess_endpoint_min moved a positive row');
            % The tail k: its maximum and its tail.
            gB=localGroupB(t); [baseB,~]=localRun(gB);
            h=strcmp(baseB.quantity,'z+0_T_event1');
            t.assertEqual(baseB.c_khat{h},'failed','Precondition: the Pareto row fails the tail k.');
            P=psyrat_gamma_difftrt_policy(); P.gate.positive.khat_max=10;
            [d,~]=localRun(gB,struct(),P);
            t.verifyEqual(d.c_khat{h},'passed','khat_max');
            % 'none' is a valid kernel option that returns no k, so the row
            % must show k unavailable (and fail), proving the tail option is
            % read from the policy.
            P=psyrat_gamma_difftrt_policy(); P.gate.positive.khat_tail='none';
            [d,~]=localRun(gB,struct(),P);
            t.verifyTrue(isnan(d.policy_khat(h)),'khat_tail');
            t.verifyEqual(d.c_khat{h},'unavailable','khat_tail');
            % The interval width.
            P=psyrat_gamma_difftrt_policy(); P.default_selection.CI=.5;
            [d,~]=localRun(g,struct(),P);
            v=g.arrays{ix}(:);
            t.verifyEqual([d.policy_thr_lower(ix) d.policy_thr_upper(ix)], ...
                [quantile(v,.25) quantile(v,.75)],'Endpoints follow the policy''s width.');
        end

        function testSamplingDecisionTruthTable(t)
            % BEHAVIOR of the decision function that audit calls for
            % report.sampling_ok. It has exactly two inputs (the helper's
            % Part 1 record and the gate's verdict), so the descriptive rows
            % cannot reach it; it is true only when both are a logical true.
            D=@PsyRATGammaDynamicTwoFacetRecovery.samplingDecision;
            mc=?PsyRATGammaDynamicTwoFacetRecovery;
            m=mc.MethodList(strcmp({mc.MethodList.Name},'samplingDecision'));
            t.assertEqual(numel(m),1);
            t.verifyEqual(numel(m.InputNames),2,'The decision must take exactly two inputs.');
            yes=struct('passed',true); no=struct('passed',false);
            % The four combinations of a sampler pass and a gate pass.
            t.verifyTrue(D(yes,true));
            t.verifyFalse(D(yes,false));
            t.verifyFalse(D(no,true));
            t.verifyFalse(D(no,false));
            % A sampler record that also carries a failing descriptive flag
            % is judged on its passed field alone.
            extra=yes; extra.policy_rows_all_ok=false;
            t.verifyTrue(D(extra,true));
            % Unavailable or malformed inputs never give true, for either input.
            bad={NaN,[],1,0,'true',"true",[true true],{true}};
            for k=1:numel(bad)
                t.verifyFalse(D(yes,bad{k}),sprintf('gate input %d',k));
                s=struct('passed',{bad{k}});
                t.verifyFalse(D(s,true),sprintf('sampler.passed input %d',k));
            end
            t.verifyFalse(D(struct('available',true),true),'Missing passed field.');
            t.verifyFalse(D(true,true),'A sampler that is not a struct.');
            t.verifyFalse(D([],true),'An empty sampler.');
            t.verifyFalse(D([yes yes],true),'A sampler that is not scalar.');
        end

        function testAuditWiresTheDecisionsWithoutTheRows(t)
            % TEXT CHECK of audit, because audit cannot run without CmdStan
            % (it reads the emitted Stan program, the chain CSV files and a
            % fitted result). It shows what the behavioral test above cannot:
            % that audit calls samplingDecision for sampling_ok, that the two
            % inputs are built from psyrat_nuts_diag and the gate verdict,
            % that recovery_ok uses the helper's own mean and SD, and that no
            % statement assigning a decision reads the descriptive rows. It
            % reads source text, not behavior. Statements continued with
            % '...' are joined and whitespace runs collapsed before comparing.
            st=localStatements(fullfile(t.projectRoot(),'tests','helpers','PsyRATGammaDynamicTwoFacetRecovery.m'));
            one=@(prefix)st(startsWith(st,prefix));
            t.verifyEqual(one('report.sampling_ok='), ...
                {'report.sampling_ok=PsyRATGammaDynamicTwoFacetRecovery.samplingDecision(report.sampler,report.gate_passed);'});
            t.verifyEqual(one('report.accepted='), ...
                {'report.accepted=report.sampling_ok && report.recovery_ok && ~strcmp(c.regime,''pilot'');'});
            t.verifyEqual(one('report.gate_passed='), ...
                {'report.gate_passed=isequal(verdict.applicable,true)&&isequal(verdict.passed,true);'});
            t.verifyEqual(one('verdict='),{'verdict=report.gate.(report.gate_analysis);'});
            t.verifyEqual(one('report.recovery_ok='), ...
                {'report.recovery_ok=all(abs(report.recovery.standardized_error_mean)<4);'});
            t.verifyEqual(one('recovery.standardized_error_mean='), ...
                {'recovery.standardized_error_mean=(mu-truth)./sigma;'});
            for prefix={'report.sampler=','report.sampler.passed='}
                s=one(prefix{1});
                t.verifyEqual(numel(s),1,['Expected one statement ' prefix{1}]);
                t.verifyFalse(any(contains(s,{'diagnostics','policy_row','policy_rows'})), ...
                    [prefix{1} ' reads per-quantity rows.']);
            end
            nuts=one('nuts=');
            t.verifyEqual(numel(nuts),1);
            t.verifyTrue(all(startsWith(nuts,'nuts=psyrat_nuts_diag(energy,')), ...
                'The sampler record comes from psyrat_nuts_diag on the energy column.');
            % No statement that reads the descriptive rows assigns a decision.
            readers=st(contains(st,{'policy_row_ok','policy_rows_all_ok'}));
            t.assertNotEmpty(readers,'Precondition: the descriptive rows are written somewhere.');
            decisions={'sampling_ok=','recovery_ok=','accepted=','gate_passed=','standardized_error_mean='};
            for k=1:numel(readers)
                t.verifyFalse(contains(readers{k},decisions), ...
                    ['A statement that reads the descriptive rows assigns a decision: ' readers{k}]);
            end
        end

        function testPolicyRowsAndLegacyRulesCanDisagree(t)
            % The legacy columns are recorded history and the policy rows are
            % descriptive; neither decides (the gate does). This shows the
            % two rule sets give different answers on the same draws.
            g=localGroupA(t); [diag,~]=localRun(g);
            % Poisson draws: MCSE about 1.3% of the mean, so the legacy 2%
            % rule passes; the tail k is unavailable, so the policy fails.
            r=diag(strcmp(diag.quantity,'sd_occ_1'),:);
            t.verifyTrue(r.legacy_point_precision_ok&&r.legacy_rule2pct_ok, ...
                'Precondition: the legacy rule passes the tied draws.');
            t.verifyFalse(r.policy_row_ok);
            % Lognormal draws (sigma 1, 2,000 independent draws): MCSE near
            % 3% of the mean, between the withdrawn 2% and the adopted 5%.
            r=diag(strcmp(diag.quantity,'z+0_PO_event1'),:);
            t.assertGreaterThan(r.mcse_abs_mean_ratio,.02, ...
                'Precondition: the seeded lognormal draws fail the withdrawn 2% rule.');
            t.verifyFalse(r.legacy_rule2pct_ok);
            t.verifyFalse(r.legacy_point_precision_ok);
            t.verifyTrue(r.policy_row_ok,['The adopted rule passes these draws (' r.policy_reason{1} ').']);
            % Under the stage-5 profile the legacy column moves, the policy
            % column does not.
            [stage5,~]=localRun(g,struct('varianceMeanPrecision',.05));
            r5=stage5(strcmp(stage5.quantity,'z+0_PO_event1'),:);
            t.verifyTrue(r5.legacy_point_precision_ok);
            t.verifyFalse(r5.legacy_rule2pct_ok);
            t.verifyEqual(stage5.policy_row_ok,diag.policy_row_ok);
        end

        function testLegacyColumnsAreUnchanged(t)
            % The legacy columns must equal what the pre-Unit-7 helper
            % computed on the same input. localLegacyOracle is that code,
            % copied verbatim from tests/helpers/PsyRATGammaDynamicTwoFacetRecovery.m
            % as of commit 16c766d (localQuantityReports and
            % meanPrecisionLimit). It is run here under both profiles.
            for c={struct(),struct('varianceMeanPrecision',.05)}
                for group={localGroupA(t),localGroupB(t)}
                    g=group{1};
                    [diag,rec]=localRun(g,c{1});
                    [x,niter,nchains]=localStack(g);
                    [od,orec]=localLegacyOracle(x,g.labels,g.truth,niter,nchains,c{1});
                    same={'quantity','rhat','ess_bulk','ess_tail','mcse_mean','mcse_sd_ratio', ...
                        'posterior_mean','mcse_abs_mean_ratio','quantity_type','is_variance_mean'};
                    for f=same
                        t.verifyTrue(isequaln(diag.(f{1}),od.(f{1})),['Legacy column changed: ' f{1}]);
                    end
                    t.verifyTrue(isequaln(diag.legacy_point_precision_ok,od.point_precision_ok));
                    t.verifyTrue(isequaln(diag.legacy_mean_precision_limit,od.mean_precision_limit));
                    t.verifyTrue(isequaln(diag.legacy_rule2pct_ok,od.point_precision_ok_original_2pct));
                    for f={'quantity','truth','mean','median','posterior_sd','lower95','upper95','covered95'}
                        t.verifyTrue(isequaln(rec.(f{1}),orec.(f{1})),['Recovery column changed: ' f{1}]);
                    end
                    t.verifyTrue(isequaln(rec.legacy_standardized_error_median,orec.standardized_error));
                    % The withdrawn names are gone, so a stored report cannot be
                    % read as if they meant the new rule.
                    for f={'point_precision_ok','mean_precision_limit','point_precision_ok_original_2pct'}
                        t.verifyFalse(ismember(f{1},diag.Properties.VariableNames),f{1});
                    end
                    t.verifyFalse(ismember('standardized_error',rec.Properties.VariableNames));
                end
            end
        end

        function testStandardizedErrorIsCenteredOnThePosteriorMean(t)
            % Harness item 7: "Standardized error uses the posterior mean".
            % For the right-skewed Pareto draws the mean and the median are far
            % apart, so the two centers give clearly different values.
            g=localGroupB(t); [diag,rec]=localRun(g);
            for k=1:numel(g.labels)
                v=g.arrays{k}(:);
                d=psyrat_mcmc_precision(g.arrays{k},'tail','none');
                t.verifyEqual(rec.standardized_error_mean(k),(mean(v)-g.truth(k))/std(v), ...
                    'RelTol',1e-12,g.labels{k});
                t.verifyEqual(rec.standardized_error_mcse(k),d.mcse_mean/d.sd,'RelTol',1e-12);
                % The decision column is built from the helper's own mean and
                % SD columns (not from the descriptive rows), exactly.
                t.verifyEqual(rec.standardized_error_mean(k), ...
                    (rec.mean(k)-rec.truth(k))/rec.posterior_sd(k));
                % Those agree with the kernel's mean and SD up to summation order.
                t.verifyEqual([rec.mean(k) rec.posterior_sd(k)], ...
                    [diag.policy_mean(k) diag.policy_sd(k)],'RelTol',1e-12);
            end
            k=find(strcmp(g.labels,'z+0_T_event1'));
            t.verifyGreaterThan(abs(rec.standardized_error_mean(k)-rec.legacy_standardized_error_median(k)),.05, ...
                'The mean-centered and median-centered errors must differ for skewed draws.');
        end

        function testRhatOfRoundingEquivalentDrawsIsOneOfThreeTieStates(t)
            % WHY THE LIVE AGREEMENT CHECK COMPARES R-HAT WITH A SET OF THREE
            % VALUES (tests/integration/TestGammaDynamicTwoFacetRecoveryChainOrder.m).
            % Two computations of the same derived quantity (the helper's
            % algebra, production's calculators) agree only to rounding. The
            % folded part of the rank-normalized split R-hat depends on how
            % rounding orders the two middle draws after folding about the
            % median (PsyRATRhatTieStates header). This test shows, on
            % synthetic arrays with the live test's draw count (4 chains by 250):
            %   (a) PsyRATRhatTieStates reproduces psyrat_mcmc_precision's
            %       R-hat as max(bulk, folded) with the native tie state;
            %   (b) relative 1e-10 noise never moves the bulk R-hat, and moves
            %       the reported R-hat only to another of the three tie-state
            %       values, only where the folded value can be the larger one;
            %   (c) that move exceeds a 1e-8 tolerance in some arrays, so an
            %       exact comparison of R-hat between the two computations
            %       is not a valid test, while the three-state rule is.
            stream=RandStream('mt19937ar','Seed',20261120);
            narrays=100; niter=250; nchains=4; ar=.3;
            changed=0; available=0; largest=0;
            for k=1:narrays
                e=randn(stream,niter,nchains); z=e;
                for it=2:niter, z(it,:)=ar*z(it-1,:)+sqrt(1-ar^2)*e(it,:); end
                x=exp(.8*z);                                  % positive, skewed, autocorrelated
                y=x.*(1+1e-10*randn(stream,niter,nchains));   % same quantity, different rounding
                dx=psyrat_mcmc_precision(x,'tail','none'); dy=psyrat_mcmc_precision(y,'tail','none');
                Sx=PsyRATRhatTieStates.compute(x); Sy=PsyRATRhatTieStates.compute(y);
                % (a) the re-implementation is the kernel's R-hat.
                t.verifyEqual(Sx.rhat_native,dx.rhat,'RelTol',1e-12,sprintf('array %d: reimplementation',k));
                t.verifyEqual(Sy.rhat_native,dy.rhat,'RelTol',1e-12,sprintf('array %d: reimplementation',k));
                % (b) the bulk part does not move at all.
                t.verifyEqual(Sy.bulk,Sx.bulk,sprintf('array %d: bulk R-hat moved',k));
                if ~Sx.available, continue; end
                available=available+1;
                t.verifyTrue(PsyRATRhatTieStates.isOneOf(dx.rhat,Sx,1e-12),sprintf('array %d: x not a tie state',k));
                t.verifyTrue(PsyRATRhatTieStates.isOneOf(dy.rhat,Sx,1e-12),sprintf('array %d: y not a tie state of x',k));
                if abs(dy.rhat-dx.rhat)>1e-12
                    changed=changed+1; largest=max(largest,abs(dy.rhat-dx.rhat));
                    t.verifyGreaterThan(max(Sx.folded_states),Sx.bulk, ...
                        sprintf('array %d: R-hat moved although the bulk value decides',k));
                end
            end
            % Non-vacuous, and (c): the move is real and larger than 1e-8.
            t.verifyGreaterThanOrEqual(available,90,'Too few arrays with an isolated middle pair.');
            t.verifyGreaterThan(changed,0,'No array changed tie state; the demonstration is vacuous.');
            t.verifyGreaterThan(largest,1e-8,'The tie-state move never exceeded 1e-8.');
            t.verifyLessThan(largest,1e-3,'The tie-state move is implausibly large for 1,000 draws.');
            t.log(matlab.unittest.Verbosity.Terse,sprintf(['R-hat tie states, 4 x %d draws: %d of %d ' ...
                'arrays changed tie state under 1e-10 noise; largest move %.3g.'],niter,changed,available,largest));
        end

        function testPolicyClassMatchesSectionThreeTwo(t)
            % Classes of section 3.2, by the helper's label conventions.
            cases={'sd_id_1','positive';'sd_occ_2','positive';'sigma_event1_at0','positive'; ...
                'z+0_O_event1','positive';'z+0_POT_contrast_variance','positive'; ...
                'z+0_residual_contrast_SD','positive';'P007_SEM_absolute_kind1','positive'; ...
                'P007_residual2','positive';'projection8_P007_SEM_relative','positive'; ...
                'z+0_G_kind1','bounded';'z-1_typical_ICCd_kind3','bounded';'P007_D','bounded'; ...
                'projection12_P007_D_kind2','bounded'; ...
                'b_1','signed';'b_sigma_2','signed';'b_dim_3','signed';'b_sigma_dim_1','signed'; ...
                'cor_p','signed';'cor_id_1_4','signed';'z+0_PO_covariance','signed'};
            for k=1:size(cases,1)
                t.verifyEqual(PsyRATGammaDynamicTwoFacetRecovery.policyClass(cases{k,1}),cases{k,2},cases{k,1});
            end
        end
    end
end

% =========================================================================
% Inputs
% =========================================================================

function g=localGroupA(t)
% Six quantities of 500 iterations by 4 chains.
[folder,expected]=localReference(t);
light=localLoadDraws(folder,expected,"light_positive");
normal=localLoadDraws(folder,expected,"normal_iid");
bounded=localLoadDraws(folder,expected,"bounded01");
poisson=localLoadDraws(folder,expected,"ties_poisson");
stuck=localLoadDraws(folder,expected,"stuck_chain");
% Lognormal draws, sigma 1, from a private seeded stream (global stream untouched).
stream=RandStream('mt19937ar','Seed',20261119);
lognormal=exp(randn(stream,500,4));
g.labels={'z+0_O_event1','b_dim_1','z+0_G_kind1','sd_occ_1','b_1','z+0_PO_event1'};
g.classes={'positive','signed','bounded','positive','signed','positive'};
g.arrays={light,normal,bounded,poisson,stuck,lognormal};
% Planted values, arbitrary but fixed: they enter only the recovery table.
g.truth=[2 0 .8 3 0 1.6];
% Rows the kernel assesses: all but the stuck chain ('constant_chain').
g.assessed=5;
end

function g=localGroupB(t)
% The Pareto fixture (1,000 iterations by 4 chains) under the three classes.
[folder,expected]=localReference(t);
heavy=localLoadDraws(folder,expected,"heavy_positive");
g.labels={'z+0_T_event1','z+0_T_covariance','z+0_D_kind2'};
g.classes={'positive','signed','bounded'};
% Rescaled into [0,1] for the bounded case; a positive rescaling changes no
% rank-based diagnostic, no relative MCSE and no tail k.
g.arrays={heavy,heavy,heavy/(1.01*max(heavy(:)))};
g.truth=[4 4 .002];
g.assessed=3;
end

function statements=localStatements(file)
% Code statements of a MATLAB file: comment-only and blank lines dropped,
% lines continued with '...' joined, whitespace runs collapsed to one space.
lines=strtrim(regexp(fileread(file),'\r?\n','split'));
lines=lines(~startsWith(lines,'%') & ~cellfun(@isempty,lines));
statements={}; buffer='';
for k=1:numel(lines)
    s=lines{k};
    if endsWith(s,'...')
        buffer=[buffer strtrim(s(1:end-3)) ' ']; %#ok<AGROW>
    else
        statements{end+1}=[buffer s]; %#ok<AGROW>
        buffer='';
    end
end
statements=regexprep(statements,'\s+',' ');
end

function [x,niter,nchains]=localStack(g)
% Columns are quantities; rows are chain 1 in iteration order, then chain 2,
% and so on: the order in which the helper stacks chain files.
[niter,nchains]=size(g.arrays{1});
x=cell2mat(cellfun(@(a)a(:),g.arrays,'UniformOutput',false));
end

function [diag,rec]=localRun(g,c,P)
if nargin<2, c=struct(); end
if nargin<3, P=[]; end
[x,niter,nchains]=localStack(g);
[diag,rec]=PsyRATGammaDynamicTwoFacetRecovery.quantityReports(x,g.labels,g.truth,niter,nchains,c,P);
end

% =========================================================================
% Expected decisions: the kernel plus the policy's numbers
% =========================================================================

function crit=localCriteria()
crit={'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_abs','c_mcse_rel_mean', ...
    'c_mcse_rel_sd','c_ess_lower','c_ess_upper','c_khat'};
end

function e=localExpected(xk,cls,P)
% Section 3.2 applied by hand to one quantity. Each rule is a triple:
% the value, the limit, and the comparison that must hold. A rule passes
% only when value and limit are finite and the comparison holds.
G=P.gate; edge=(1-P.default_selection.CI)/2; v=xk(:);
e.thr=[quantile(v,edge) quantile(v,1-edge)];
tailOption='none';
if strcmp(cls,'positive'), tailOption=G.positive.khat_tail; end
d=psyrat_mcmc_precision(xk,'thresholds',e.thr,'tail',tailOption);
e.d=d;
lt=@(a,b)a<b; le=@(a,b)a<=b; ge=@(a,b)a>=b;
rules={'c_rhat',d.rhat,G.rhat_max,lt; 'c_ess_bulk',d.ess_bulk,G.ess_bulk_min,ge; ...
    'c_ess_tail',d.ess_tail,G.ess_tail_min,ge};
switch cls
    case 'bounded'
        rules=[rules; {'c_mcse_abs',d.mcse_mean,G.bounded.mcse_abs_max,le}];
    case 'positive'
        rules=[rules; {'c_mcse_rel_mean',d.mcse_mean,G.positive.mcse_rel_mean_max*abs(d.mean),le; ...
            'c_mcse_rel_sd',d.mcse_mean,G.positive.mcse_rel_sd_max*d.sd,le; ...
            'c_ess_lower',d.ess_at(1),G.positive.ess_endpoint_min,ge; ...
            'c_ess_upper',d.ess_at(2),G.positive.ess_endpoint_min,ge; ...
            'c_khat',d.khat,G.positive.khat_max,lt}];
    case 'signed'
        rules=[rules; {'c_mcse_rel_sd',d.mcse_mean,G.signed.mcse_rel_sd_max*d.sd,le; ...
            'c_ess_lower',d.ess_at(1),G.signed.ess_endpoint_min,ge; ...
            'c_ess_upper',d.ess_at(2),G.signed.ess_endpoint_min,ge}];
end
for c=localCriteria(), e.(c{1})='not_applicable'; end
for j=1:size(rules,1)
    if ~(isfinite(rules{j,2})&&isfinite(rules{j,3}))
        e.(rules{j,1})='unavailable';
    elseif rules{j,4}(rules{j,2},rules{j,3})
        e.(rules{j,1})='passed';
    else
        e.(rules{j,1})='failed';
    end
end
states=cellfun(@(c)e.(c),localCriteria(),'UniformOutput',false);
e.ok=~strcmp(d.status,'unavailable')&&all(strcmp(states(1:3),'passed')) ...
    &&all(ismember(states,{'passed','not_applicable'}));
end

% =========================================================================
% LEGACY ORACLE: the pre-Unit-7 helper code, copied verbatim (commit
% 16c766d, tests/helpers/PsyRATGammaDynamicTwoFacetRecovery.m, function
% localQuantityReports and static method meanPrecisionLimit). Two
% differences only: the call to meanPrecisionLimit is redirected to the copy
% below, and a five-line comment block before the table is left out. Do not
% edit: it is the record against which the legacy columns are checked.
% =========================================================================

function [diagnostics,recovery]=localLegacyOracle(x,labels,truth,niter,nchains,c)
n=size(x,2); rh=zeros(n,1); bulk=rh; tail=rh; mcse=rh; ratio=rh;
mu=mean(x,1)'; sigma=std(x,0,1)'; med=median(x,1)'; lo=rh; hi=rh;
quantityType=repmat({'signed_or_raw'},n,1); pointPrecision=true(n,1);
originalPrecision=true(n,1);meanLimit=NaN(n,1);varianceMean=false(n,1);
for k=1:n
    d=psyrat_rank_diagnostics(reshape(x(:,k),niter,nchains));
    rh(k)=d.rhat; bulk(k)=d.ess_bulk; tail(k)=d.ess_tail; mcse(k)=d.mcse_mean; ratio(k)=mcse(k)/sigma(k);
    s=sort(x(:,k)); edges=1+(size(x,1)-1)*[.025 .975];
    lo(k)=interp1((1:size(x,1))',s,edges(1)); hi(k)=interp1((1:size(x,1))',s,edges(2));
    quantityType{k}=PsyRATGammaDynamicTwoFacetRecovery.precisionType(labels{k});
    varianceMean(k)=PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(labels{k});
    if strcmp(quantityType{k},'positive_scale')
        assert(all(x(:,k)>=0)&&mu(k)>0,'recovery:precision_type', ...
            'Positive-scale precision target has invalid support: %s.',labels{k});
        meanLimit(k)=localLegacyMeanPrecisionLimit(labels{k},c);
        originalPrecision(k)=mcse(k)/abs(mu(k))<.02;
        pointPrecision(k)=mcse(k)/abs(mu(k))<meanLimit(k);
    elseif strcmp(quantityType{k},'bounded_coefficient')
        assert(all(x(:,k)>=0&x(:,k)<=1),'recovery:precision_type', ...
            'Bounded coefficient has invalid support: %s.',labels{k});
        pointPrecision(k)=mcse(k)<.005;
        originalPrecision(k)=pointPrecision(k);
    end
end
diagnostics=table(labels(:),rh,bulk,tail,mcse,ratio,mu,mcse./abs(mu),quantityType,pointPrecision, ...
    'VariableNames',{'quantity','rhat','ess_bulk','ess_tail','mcse_mean','mcse_sd_ratio', ...
    'posterior_mean','mcse_abs_mean_ratio','quantity_type','point_precision_ok'});
diagnostics.is_variance_mean=varianceMean;
diagnostics.mean_precision_limit=meanLimit;
diagnostics.point_precision_ok_original_2pct=originalPrecision;
truth=truth(:); standardized=(med-truth)./sigma;
recovery=table(labels(:),truth,mu,med,sigma,lo,hi,truth>=lo&truth<=hi,standardized, ...
    'VariableNames',{'quantity','truth','mean','median','posterior_sd','lower95','upper95','covered95','standardized_error'});
end

function limit=localLegacyMeanPrecisionLimit(label,c)
limit=.02;
if isfield(c,'varianceMeanPrecision')
    assert(isscalar(c.varianceMeanPrecision)&&isnumeric(c.varianceMeanPrecision)&& ...
        isfinite(c.varianceMeanPrecision)&&ismember(c.varianceMeanPrecision,[.02 .05]), ...
        'recovery:precisionProfile','Unknown variance-mean precision profile.');
    if PsyRATGammaDynamicTwoFacetRecovery.isVarianceMean(label)
        limit=c.varianceMeanPrecision;
    end
end
end

% =========================================================================
% Fixture access (as in tests/TestMcmcPrecision.m)
% =========================================================================

function [folder,expected]=localReference(t)
folder=fullfile(t.projectRoot(),'tests','fixtures','mc_precision');
expected=readtable(fullfile(folder,'expected.csv'),'TextType','string');
end

function x=localLoadDraws(folder,expected,name)
% float64, little endian, column major; iterations by chains.
k=find(expected.name==name);
assert(isscalar(k),'Reference row not found or not unique: %s',name);
fid=fopen(fullfile(folder,char(name+".bin")),'rb','ieee-le');
assert(fid>0,'Cannot open fixture %s',name);
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
x=fread(fid,[expected.iterations(k),expected.chains(k)],'double');
assert(isequal(size(x),[expected.iterations(k),expected.chains(k)]),'Fixture %s is truncated.',name);
end
