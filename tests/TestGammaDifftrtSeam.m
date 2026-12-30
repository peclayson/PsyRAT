classdef TestGammaDifftrtSeam < PsyRATTestBase
    %TESTGAMMADIFFTRTSEAM The per-draw seam of the Gamma two-facet dynamic
    %difference analyses 15/16: the optional per-draw outputs of the four
    %calculators and psyrat_gamma_difftrt_metrics, the 'return_draws' option of
    %psyrat_dynrel_summary, and the driver psyrat_gamma_difftrt_reported_draws.
    %
    %No CmdStan. The results are synthetic, laid out as the engine stores them
    %(the layout of TestGammaDynamicTwoFacetSummary's fixture). That fixture and
    %the analysis-20 fixtures of TestModularCutCopulaTrtReliability are local
    %functions of their class files and cannot be called from here, so
    %condensed copies are kept at the end of this file. The 15/16 fixture differs
    %from its model in one deliberate way: every draw differs from every other,
    %in an order that is neither sorted nor symmetric, so that a seam returning
    %draws in another order, or from another quantity, cannot pass.
    %
    %What the tests establish:
    % - every reduction of the seam's draws equals, with isequal, the number the
    %   summary stores for that quantity, across both analyses, one and two
    %   moderators, two strata, both surface targets and three interval widths;
    % - a summary computed from one draw alone equals that draw of the seam, so
    %   the seam returns what is reduced rather than a look-alike;
    % - default numerical outputs equal the committed files run in the
    %   same session, with presentation revisions checked separately;
    % - each self-check fires on the fault it exists for;
    % - analysis 20 refuses a per-draw request by error.
    %What they do NOT establish: anything about the scientific correctness of
    %the coefficients, which other classes test.

    methods (Test)

        function testEveryReductionEqualsTheStoredSummaryNumber(t)
            %The main contract. The comparator here is an independent default
            %summary call made by the test, located by the moderator values
            %and symbols the driver reports, not the driver's own 'printed'
            %field, so a driver that read draws and comparator from the same
            %wrong place would still fail.
            widths = [.90 .95 .99];
            noccs = {[],4,'observed'};
            obses = {[],[],[5 9]};
            for subject = [false true]
                for ndim = [1 2]
                    REL = localGammaRel(subject,ndim);
                    for target = {'population_marginal','typical_person'}
                        for w = 1:3
                            sel = struct('CI',widths(w),'ngrid',3,'reltype',w, ...
                                'surface_target',target{1});
                            sel.nocc = noccs{w};
                            sel.obs = obses{w};
                            S = localSummaries(REL,sel);
                            for s = 1:2
                                ctx = sprintf('analysis %d, %d moderator(s), %s, CI %.2f, stratum %d', ...
                                    15+subject,ndim,target{1},widths(w),s);
                                Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel);
                                t.verifyTrue(Q.seam_ok,[ctx ': ' strjoin(Q.reasons,' | ')]);
                                t.verifyEmpty(Q.reasons,ctx);
                                t.verifyEqual(Q.ci,widths(w),ctx);
                                t.verifyEqual(Q.ndraws,7,ctx);
                                localVerifyRecords(t,Q,S,s,sel.reltype,ndim,subject,ctx);
                            end
                        end
                    end
                end
            end
        end

        function testTableRecordsMatchTheTableAndClassesAreExplicit(t)
            %One record per variance-table row, in row order, named by symbol;
            %every name unique; and the class of a sample of symbols from each
            %pattern of the explicit map.
            for subject = [false true]
                for ndim = [1 2]
                    REL = localGammaRel(subject,ndim);
                    ctx = sprintf('analysis %d, %d moderator(s)',15+subject,ndim);
                    Q = psyrat_gamma_difftrt_reported_draws(REL,1,struct('ngrid',3));
                    t.assertTrue(Q.seam_ok,[ctx ': ' strjoin(Q.reasons,' | ')]);
                    summ = psyrat_dynrel_summary(REL,'ngrid',3,'return_draws',true);
                    T = summ.strata(1).varcomp;
                    vc = Q.quantities(strcmp({Q.quantities.profile},'table'));
                    t.verifyNumElements(vc,height(T),ctx);
                    t.verifyNumElements(summ.strata(1).varcomp_draws,height(T),ctx);
                    t.verifyEqual(reshape({vc.name},[],1),strcat('varcomp.',T.symbol),ctx);
                    names = {Q.quantities.name};
                    t.verifyEqual(numel(unique(names)),numel(names),[ctx ': names are not unique']);
                    t.verifyTrue(all(ismember({Q.quantities.class},{'bounded','positive','signed'})),ctx);

                    if ndim == 1; corner = 'corner_2'; else; corner = 'corner_21'; end
                    expect = { ...
                        'varcomp.sigma^2_p_delta(0)','positive'; 'varcomp.sigma^2_pt,1(0)','positive'; ...
                        'varcomp.sigma_pt,12(0)','signed'; 'varcomp.R_2(0)','positive'; ...
                        'varcomp.Q_1(0)','positive'; 'varcomp.sigma^2_pto,e,2(0)','positive'; ...
                        'varcomp.sigma^2_pto,e_delta(0)','positive'; 'varcomp.sigma_pto,12(0)','signed'; ...
                        'varcomp.alpha_1(0)','signed'; 'varcomp.logsigma_2(0)','signed'; ...
                        'varcomp.sigma_1(0)','positive'; 'varcomp.s_sigma,2','positive'; ...
                        'varcomp.s_io,1','positive'; 'varcomp.rho_p','signed'; ...
                        'varcomp.rho_po','signed'; 'varcomp.rho_ps,2','signed'; ...
                        'varcomp.b_dim,1_1','signed'; 'varcomp.b_sigma_dim,2_1','signed'; ...
                        'surface.CES.reference.G','bounded'; ['surface.CE.' corner '.ICCd'],'bounded'; ...
                        'surface.reference.sige','positive'; ['surface.' corner '.sige'],'positive'};
                    if ndim == 2
                        expect = [expect; {'varcomp.b_dim,2_3','signed'; 'varcomp.b_sigma_dim,1_2','signed'}]; %#ok<AGROW>
                    end
                    if subject
                        expect = [expect; {'varcomp.rho_sigma1,sigma2','signed'; ...
                            'participant.30.D','bounded'; 'participant.10.ICCg','bounded'; ...
                            'participant.20.SEMg','positive'; 'participant.20.SEMd','positive'}]; %#ok<AGROW>
                    end
                    for e = 1:size(expect,1)
                        hit = strcmp(names,expect{e,1});
                        t.verifyEqual(nnz(hit),1,[ctx ': ' expect{e,1}]);
                        if nnz(hit) == 1
                            t.verifyEqual(Q.quantities(hit).class,expect{e,2},[ctx ': ' expect{e,1}]);
                        end
                    end
                end
            end
        end

        function testSingleDrawSummaryEqualsTheSeamDraw(t)
            %The proof that the seam returns what is reduced. A summary of a
            %result cut down to draw k alone reports, for every quantity, the
            %value of that quantity at draw k; the seam's draws(k) must equal
            %it. A vector from another quantity, another grid point, another
            %participant or another draw order would not.
            %
            %Coverage: both analyses, one and two moderators, both surface
            %targets, each of the three coefficient types as the selected one
            %(it decides the participant table and the residual-SD record),
            %both strata.
            %
            %Tolerance. With one moderator each draw is computed on its own
            %row with no matrix product, and the comparison is isequal. With
            %two, the log-mean and log-SD surfaces are matrix-vector products
            %(draws x 3 times 3 x 1), and BLAS may round a one-row product
            %differently from a seven-row one in the last bit; RelTol 1e-12
            %admits that and nothing else, because the draws of every
            %quantity differ from one another by far more (checked below).
            targets = {'population_marginal','typical_person'};
            for subject = [false true]
                for ndim = [1 2]
                    REL = localGammaRel(subject,ndim);
                    for tg = 1:2
                        for rt = 1:3
                            sel = struct('CI',.95,'ngrid',3,'reltype',rt,'nocc',4, ...
                                'surface_target',targets{tg});
                            ctx = sprintf('analysis %d, %d moderator(s), %s, reltype %d', ...
                                15+subject,ndim,targets{tg},rt);
                            Qall = psyrat_gamma_difftrt_reported_draws(REL,'all',sel);
                            t.assertNumElements(Qall,2,ctx);
                            for s = 1:2
                                Q = Qall(s);
                                t.assertTrue(Q.seam_ok,[ctx ': ' strjoin(Q.reasons,' | ')]);
                                for r = 1:numel(Q.quantities)
                                    t.verifyGreaterThan(numel(unique(Q.quantities(r).draws)),1, ...
                                        [ctx ', fixture premise: draws vary, ' Q.quantities(r).name]);
                                end
                                for k = [1 4 7]
                                    Sk = localSummaries(localOneDraw(REL,k),sel);
                                    nchecked = 0;
                                    for r = 1:numel(Q.quantities)
                                        q = Q.quantities(r);
                                        [e,found] = localStored(Sk,s,q,sel.reltype);
                                        if ~found; continue; end
                                        msg = sprintf('%s, stratum %d, %s, draw %d',ctx,s,q.name,k);
                                        if ndim == 1
                                            t.verifyTrue(isequal(q.draws(k),e(1)), ...
                                                sprintf('%s: %.17g vs %.17g',msg,q.draws(k),e(1)));
                                        else
                                            t.verifyEqual(q.draws(k),e(1),'RelTol',1e-12,msg);
                                        end
                                        nchecked = nchecked + 1;
                                    end
                                    %Every record with a stored comparator has a
                                    %single-draw number; make sure all were used.
                                    t.verifyEqual(nchecked,nnz([Q.quantities.has_stored_comparator]),ctx);
                                    t.verifyGreaterThan(nchecked,80,ctx);
                                end
                            end
                        end
                    end
                end
            end
        end

        function testStrataVectorAndAllMatchScalarCalls(t)
            %One call for several strata must return, element by element,
            %what one call per stratum returns, in the requested order.
            REL = localGammaRel(true,1);
            sel = struct('ngrid',3,'nocc',4);
            one = psyrat_gamma_difftrt_reported_draws(REL,1,sel);
            two = psyrat_gamma_difftrt_reported_draws(REL,2,sel);
            t.verifySize(one,[1 1]);
            all2 = psyrat_gamma_difftrt_reported_draws(REL,'all',sel);
            rev = psyrat_gamma_difftrt_reported_draws(REL,[2 1],sel);
            t.verifyTrue(isequaln(all2,[one two]));
            t.verifyTrue(isequaln(rev,[two one]));
            t.verifyEqual([all2.stratum],[1 2]);
        end

        function testReferenceComparatorFlagFollowsTheGrid(t)
            %The reference profile has a stored comparator only where zero is
            %a grid node (stratum 2 of the fixture, not stratum 1); corners,
            %table rows and participants always have one.
            Q = psyrat_gamma_difftrt_reported_draws(localGammaRel(true,2),'all',struct('ngrid',3));
            for s = 1:2
                t.assertTrue(Q(s).seam_ok,strjoin(Q(s).reasons,' | '));
                q = Q(s).quantities;
                ref = strcmp({q.profile},'reference');
                t.verifyTrue(all([q(~ref).has_stored_comparator]));
                t.verifyEqual(unique([q(ref).has_stored_comparator]),s == 2);
                for r = 1:numel(q)
                    t.verifyEqual(q(r).has_stored_comparator,any(q(r).has_printed),q(r).name);
                end
            end
        end

        function testParticipantDrawColumnsFollowTheStoredRowOrder(t)
            %Analysis 16: column c of every per-draw participant array belongs
            %to row c of the stored table, with identifiers that are not
            %sorted (ids 30, 10, 20; id2 2, 3, 1), so a sort anywhere would
            %show. Each column is checked against a call for that participant
            %alone.
            for ndim = [1 2]
                REL = localGammaRel(true,ndim);
                s = 1;
                ssinfo = REL.out.ssinfo{s};
                t.assertFalse(issorted(ssinfo.id),'fixture premise: ids unsorted');
                t.assertFalse(issorted(ssinfo.id2),'fixture premise: id2 unsorted');
                pargs = [localArgs(REL,s,4,3,.95),{'er_ss1',cell2mat(REL.out.er_var_ss1{s}), ...
                    'er_ss2',cell2mat(REL.out.er_var_ss2{s})}];
                [gen,dep,pd] = psyrat_ssrel_diffdynrel_trt_gamma_ls(pargs{:},'idtable',ssinfo);
                nsub = height(ssinfo);
                t.verifyEqual(pd.id,ssinfo.id);
                t.verifyEqual(pd.id2,ssinfo.id2);
                t.verifySize(pd.G.coeff,[7 nsub]);
                for c = 1:nsub
                    [g1,~,p1] = psyrat_ssrel_diffdynrel_trt_gamma_ls(pargs{:},'idtable',ssinfo(c,:));
                    for f = {'coeff','icc','sem'}
                        t.verifyTrue(isequal(p1.G.(f{1}),pd.G.(f{1})(:,c)), ...
                            sprintf('G.%s, participant row %d',f{1},c));
                        t.verifyTrue(isequal(p1.D.(f{1}),pd.D.(f{1})(:,c)), ...
                            sprintf('D.%s, participant row %d',f{1},c));
                    end
                    t.verifyTrue(isequal(g1.rel_pt,gen.rel_pt(c)));
                    t.verifyTrue(isequal(gen.rel_pt(c),mean(pd.G.coeff(:,c))));
                    t.verifyTrue(isequal(dep.sem_pt(c),mean(pd.D.sem(:,c))));
                end
                %Participants differ, so a permuted column could not pass.
                for c1 = 1:nsub
                    for c2 = c1+1:nsub
                        t.verifyFalse(isequal(pd.G.coeff(:,c1),pd.G.coeff(:,c2)));
                    end
                end
                %The stored table and the driver keep the same order.
                summ = psyrat_dynrel_summary(REL,'ngrid',3,'nocc',4,'reltype',3);
                t.verifyEqual(summ.strata(s).ssrel_table.id,ssinfo.id);
                Q = psyrat_gamma_difftrt_reported_draws(REL,s,struct('ngrid',3,'nocc',4));
                t.assertTrue(Q.seam_ok,strjoin(Q.reasons,' | '));
                prof = {Q.quantities.profile};
                prof = unique(prof(startsWith(prof,'participant:')),'stable');
                t.verifyEqual(prof(:),cellstr("participant:" + string(ssinfo.id)));
                for c = 1:nsub
                    hit = strcmp({Q.quantities.name},sprintf('participant.%d.G',ssinfo.id(c)));
                    t.assertEqual(nnz(hit),1);
                    t.verifyTrue(isequal(Q.quantities(hit).draws,pd.G.coeff(:,c)));
                end
            end
        end

        function testEachInjectedFaultIsCaughtByItsOwnCheck(t)
            %Each self-check must fire on the fault it exists for. The faults
            %are injected through sel.fault, a documented test seam that can
            %only remove trust (it always adds 'fault_injected:<name>'); the
            %assertions require the SPECIFIC reason as well, so the marker
            %alone cannot satisfy them.
            REL = localGammaRel(true,2);
            base = struct('ngrid',3,'nocc',4);
            clean = psyrat_gamma_difftrt_reported_draws(REL,1,base);
            t.assertTrue(clean.seam_ok,strjoin(clean.reasons,' | '));

            for bad = {3,0,1.5,[1 3],[],'1','none',true}
                Q = psyrat_gamma_difftrt_reported_draws(REL,bad{1},base);
                t.verifyNumElements(Q,1);
                t.verifyFalse(Q.seam_ok);
                t.verifyTrue(any(startsWith(Q.reasons,'bad_stratum_index:')),strjoin(Q.reasons,' | '));
            end

            %Each row: the fault, then every reason prefix it must produce.
            %permute_draws reverses one surface vector, one table vector and
            %one participant vector; their means and quantiles are (up to
            %summation order) unchanged, so only the draw-order probes can
            %catch it, on all three paths.
            cases = {'swap_stratum',{'printed_mismatch:'}; ...
                'swap_corner',{'printed_mismatch:surface.'}; ...
                'drop_row_draws',{'table_row_without_draws:varcomp.'}; ...
                'truncate_draws',{'draws_length_mismatch:varcomp.'}; ...
                'unknown_symbol',{'unknown_symbol:sigma^2_unlisted(0)'}; ...
                'permute_draws',{'draw_order_mismatch:surface.CE.corner_11.G', ...
                    'draw_order_mismatch:varcomp.','draw_order_mismatch:participant.'}};
            for k = 1:size(cases,1)
                sel = base; sel.fault = cases{k,1};
                Q = psyrat_gamma_difftrt_reported_draws(REL,1,sel);
                t.verifyFalse(Q.seam_ok,cases{k,1});
                t.verifyTrue(any(strcmp(Q.reasons,['fault_injected:' cases{k,1}])),cases{k,1});
                for e = 1:numel(cases{k,2})
                    t.verifyTrue(any(startsWith(Q.reasons,cases{k,2}{e})), ...
                        [cases{k,1} ' should give ' cases{k,2}{e} ': ' strjoin(Q.reasons,' | ')]);
                end
                t.verifyFalse(any(startsWith(Q.reasons,'calculator_error:')), ...
                    [cases{k,1} ': ' strjoin(Q.reasons,' | ')]);
            end
            %The order probes fire only where a vector was reversed.
            sel = base; sel.fault = 'permute_draws';
            Q = psyrat_gamma_difftrt_reported_draws(REL,1,sel);
            hits = Q.reasons(startsWith(Q.reasons,'draw_order_mismatch:'));
            t.verifyEqual(sort(hits(:)),sort({'draw_order_mismatch:surface.CE.corner_11.G'; ...
                'draw_order_mismatch:varcomp.sigma_p,12(0)'; ...
                'draw_order_mismatch:participant.30.G'}));

            %A swapped corner is caught at the corners and nowhere else, with
            %one moderator as with two.
            for ndim = [1 2]
                R = localGammaRel(false,ndim);
                Q = psyrat_gamma_difftrt_reported_draws(R,1,struct('ngrid',3,'fault','swap_corner'));
                hits = Q.reasons(startsWith(Q.reasons,'printed_mismatch:'));
                t.verifyNotEmpty(hits);
                t.verifyTrue(all(contains(hits,'.corner_')),strjoin(hits,' | '));
            end

            %A misspelled setting is refused, never replaced by a default.
            Q = psyrat_gamma_difftrt_reported_draws(REL,1,struct('ci',.9));
            t.verifyFalse(Q.seam_ok);
            t.verifyEqual(Q.reasons,{'unknown_sel_field:ci'});
        end

        function testOrderCheckHoldsAtALargeDrawCount(t)
            %The order probes compare a value computed on a one-row array with
            %the same value computed on the full array. MATLAB does not
            %document that exp, expm1, log1p, sqrt or row reductions give the
            %same bits for both, and a seven-draw fixture may never leave a
            %small-array code path. This runs the driver end to end on 4,001
            %draws from an explicit seeded stream and requires seam_ok, so a
            %clean result cannot be refused at a realistic array size.
            rs = RandStream('mt19937ar','Seed',20261119);
            off = 2*rand(rs,4001,1) - 1;    %each in [-1,1], as the fixture requires
            for ndim = [1 2]
                REL = localGammaRel(true,ndim,off);
                Q = psyrat_gamma_difftrt_reported_draws(REL,'all',struct('ngrid',3,'nocc',4));
                t.assertNumElements(Q,2);
                for s = 1:2
                    t.verifyTrue(Q(s).seam_ok,sprintf('%d moderator(s), stratum %d: %s', ...
                        ndim,s,strjoin(Q(s).reasons,' | ')));
                    t.verifyEqual(Q(s).ndraws,4001);
                end
            end
        end

        function testLateErrorKeepsEarlierRecordsAndReasons(t)
            %An error late in a stratum must not discard what that stratum
            %already found. The 'late_error' test seam drops the draws of table
            %row 1 (an early reason) and then raises an error after the table.
            REL = localGammaRel(true,1);
            Q = psyrat_gamma_difftrt_reported_draws(REL,'all', ...
                struct('ngrid',3,'nocc',4,'fault','late_error'));
            t.assertNumElements(Q,2);
            summ = psyrat_dynrel_summary(REL,'ngrid',3,'nocc',4);
            for s = 1:2
                r = Q(s).reasons;
                t.verifyFalse(Q(s).seam_ok);
                t.verifyTrue(any(strcmp(r,'fault_injected:late_error')),strjoin(r,' | '));
                t.verifyTrue(any(startsWith(r,'table_row_without_draws:varcomp.')),strjoin(r,' | '));
                t.verifyTrue(any(startsWith(r,'calculator_error:dynrel:seamtestlateerror:')), ...
                    strjoin(r,' | '));
                %The surface and table records built before the error are
                %returned; the participant records (after it) are not.
                prof = {Q(s).quantities.profile};
                t.verifyTrue(any(startsWith(prof,'corner_')));
                t.verifyEqual(nnz(strcmp(prof,'table')),height(summ.strata(s).varcomp));
                t.verifyFalse(any(startsWith(prof,'participant:')));
            end
        end

        function testOtherDesignsAreRefusedByName(t)
            %Any result other than gamma location-scale 15/16 returns the one
            %reason 'not_gamma_difftrt' and no quantities, without an error.
            g = localGammaRel(false,1);
            others = {[], struct(), local20REL()};
            r = g; r.family = 'gaussian'; others{end+1} = r;
            r = g; r.gammascale = 1; others{end+1} = r;
            r = g; r.analysis = 'ic_dynrel'; others{end+1} = r;
            for k = 1:numel(others)
                Q = psyrat_gamma_difftrt_reported_draws(others{k},1,struct('ngrid',3));
                t.verifyFalse(Q.seam_ok);
                t.verifyEqual(Q.reasons,{'not_gamma_difftrt'});
                t.verifyEmpty(Q.quantities);
            end
        end

        function testAnalysis20RefusesPerDrawOutput(t)
            %Analysis 20 reaches the two shared calculators through their
            %concurrent (and harmonic) paths. A per-draw request there is the
            %documented error dynrel:perdrawunavailable, raised before any
            %work, never an empty output. Its default calls are compared with
            %the committed files in testDefaultCallsMatchTheCommittedFiles.
            a = local20Args();
            surf = [localDrop(a,{'er_ss1','er_ss2','mu_ss1','mu_ss2','idtable'}), ...
                {'z1',[-1 0 1],'obs',20}];
            t.verifyError(@() localCall('psyrat_rel_diffdynrel_trt_gamma_ls',2,surf), ...
                'dynrel:perdrawunavailable');
            t.verifyError(@() localCall('psyrat_rel_diffdynrel_trt_gamma_ls',2,localDrop(surf,{'rho'})), ...
                'dynrel:perdrawunavailable');
            t.verifyError(@() localCall('psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls',4,a), ...
                'dynrel:perdrawunavailable');

            %The production output counts still run and agree with each other.
            [g3,d3,~] = psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls(a{:});
            [g2,d2] = psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls(a{:});
            t.verifyTrue(isequaln({g2,d2},{g3,d3}));
            one = psyrat_rel_diffdynrel_trt_gamma_ls(surf{:});
            t.verifyTrue(all(isfinite(one.G.pt)));

            %The summary option is ignored for analysis 20, as documented.
            REL = local20REL();
            plain = psyrat_dynrel_summary(REL,'CI',.95,'ngrid',4);
            asked = psyrat_dynrel_summary(REL,'CI',.95,'ngrid',4,'return_draws',true);
            t.verifyTrue(isequaln(plain,asked));
            t.verifyFalse(isfield(asked.strata,'varcomp_draws'));
        end

        function testDefaultCallsMatchTheCommittedFiles(t)
            %WHY THIS IS A REAL BEFORE/AFTER COMPARISON. The committed versions
            %of the six seam files and target helper are written into a fresh folder
            %and put first on the path; the same calls on the same inputs are
            %then made once with the working-tree files and once with the
            %committed ones in this session. After checking the intentional
            %presentation changes, all remaining fields must pass isequaln.
            %
            %THE BASE IS PINNED to the commit the seam was built on
            %(de6d7e5e1360d363dd748673e7381fe65f7dcdfe, which predates every
            %seam edit), so the comparison stays a before/after comparison
            %after the seam is committed. PSYRAT_SEAM_BASE_REF overrides it.
            %A later numerical change will fail here. If that change is
            %intentional, move the base on purpose, never to HEAD by default.
            %
            %WHAT HAPPENS WHEN THE BASE CANNOT BE READ.
            % - On a development checkout (marked by .gitattributes, which the
            %   release manifest export-ignores; TestDocumentationIntegrity
            %   uses the same marker), git is required: if MATLAB's system
            %   cannot run it, the test FAILS, as it does when the base cannot
            %   be read or the copies are identical to the working files.
            % - In a staged export or the consumer repository (no
            %   .gitattributes; their history never contains a development
            %   commit), the committed files are read from their copies in
            %   tests/fixtures/development_checkout. A development checkout
            %   requires those copies to equal the base.
            root = t.projectRoot();
            files = {'subroutines/calculation/psyrat_dynrel_summary.m', ...
                'subroutines/calculation/psyrat_gamma_difftrt_metrics.m', ...
                'subroutines/calculation/psyrat_rel_diffdynrel_trt_gamma_ls.m', ...
                'subroutines/calculation/psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m', ...
                'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls.m', ...
                'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_gamma_ls.m', ...
                'subroutines/calculation/psyrat_gamma_difftrt_target.m'};
            ref = getenv('PSYRAT_SEAM_BASE_REF'); pinned = isempty(ref);
            if pinned; ref = 'de6d7e5e1360d363dd748673e7381fe65f7dcdfe'; end
            devcheckout = isfile(fullfile(root,'.gitattributes'));
            t.assertTrue(devcheckout || pinned,'PSYRAT_SEAM_BASE_REF needs a development checkout.');
            if devcheckout
                [gitstatus,gitmsg] = system('git --version');
                t.assertEqual(gitstatus,0,sprintf(['MATLAB cannot run git on this development ' ...
                    'checkout (%s), so default calls cannot be compared with the pre-seam ' ...
                    'files.'],strtrim(gitmsg)));
                [status,msg] = system(sprintf('git -C "%s" rev-parse --verify --quiet "%s^{commit}"',root,ref));
                t.assertEqual(status,0,sprintf(['The pinned base %s cannot be read in this ' ...
                    'development checkout (%s), so default calls cannot be compared with ' ...
                    'the pre-seam files.'],ref,strtrim(msg)));
            end

            names = cell(size(files));
            for k = 1:numel(files)
                [~,names{k}] = fileparts(files{k});
            end
            tmp = tempname;
            mkdir(tmp);
            cleanup = onCleanup(@() localRemoveCopies(tmp,names)); %#ok<NASGU>
            identical = true;
            for k = 1:numel(files)
                dest = fullfile(tmp,[names{k} '.m']);
                stored = fullfile(root,'tests','fixtures','development_checkout',[names{k} '.m.txt']);
                t.assertTrue(isfile(stored),['missing ' stored]);
                if devcheckout
                    [status,msg] = system(sprintf('git -C "%s" show "%s:%s" > "%s"',root,ref,files{k},dest));
                    t.assertEqual(status,0,sprintf('git show failed for %s at %s: %s', ...
                        files{k},ref,strtrim(msg)));
                    if pinned
                        t.assertTrue(strcmp(fileread(stored),fileread(dest)), ...
                            sprintf('The stored copy of %s differs from the pinned base.',files{k}));
                    end
                else
                    copyfile(stored,dest);
                end
                identical = identical && strcmp(fileread(dest),fileread(fullfile(root,files{k})));
            end
            t.assertFalse(identical,sprintf(['The files at %s are identical to the working ' ...
                'files, so this would compare each file with itself. The base must ' ...
                'predate the per-draw seam.'],ref));

            calls = localDefaultCalls();
            after = localRunCalls(calls);
            addpath(tmp,'-begin');   %PsyRATTestBase restores the path at teardown
            clear(names{:});
            [~,leaf] = fileparts(tmp);
            for k = 1:numel(names)
                t.assertTrue(contains(which(names{k}),leaf), ...
                    sprintf('%s does not resolve to the committed copy',names{k}));
            end
            before = localRunCalls(calls);
            rmpath(tmp);
            clear(names{:});
            %Check the presentation fields independently, then remove only
            %the changed fields. All remaining target properties and every
            %numerical value stay in the exact historical comparison.
            projection = ['Surfaces project balanced crossed designs with nested ordinal trial sets ' ...
                'and shared occasions; they are not exact averages of irregular observed cells.'];
            newNote = ['Gamma dynamic two-facet difference. ' projection];
            oldNote = ['DEVELOPMENT-ONLY: gamma dynamic two-facet difference. ' ...
                'Component recovery is not established across realistic occasion counts. ' projection];
            for k = 1:numel(calls)
                if ~strcmp(calls(k).fn,'psyrat_dynrel_summary')
                    continue
                end
                s = after{k}{1};
                old = before{k}{1};
                what = calls(k).label;
                analysis = calls(k).args{1}.analysis;
                is1516 = any(strcmp(analysis, ...
                    {'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
                t.verifyFalse(isfield(old,'gamma_difftrt_label'),what);
                t.verifyFalse(isfield(old,'d_occasion_notice'),what);
                expectedNotice = '';
                if strcmp(what,'summary, analysis 20')
                    expectedNotice = ['Only two occasions were fitted. D can be sensitive to the prior for ' ...
                        'between-occasion variance. Report the interval and check plausible priors where possible.'];
                end
                t.verifyEqual(s.d_occasion_notice,expectedNotice,what);
                s = rmfield(s,'d_occasion_notice');
                if is1516
                    t.assertTrue(isfield(s,'gamma_difftrt_label') && isstruct(s.gamma_difftrt_label),what);
                    localVerifyLabel(t,s.gamma_difftrt_label,localExpectedLabel(analysis),what);
                    t.verifyEqual(s.design_note,newNote,what);
                    t.verifyEqual(old.design_note,oldNote,what);
                    t.verifyEqual(old.gamma_difftrt_target.version,1,what);
                    t.verifyEqual(old.gamma_difftrt_target.maturity,'development_only',what);
                    t.verifyEqual(s.gamma_difftrt_target.version,2,what);
                    t.verifyFalse(isfield(s.gamma_difftrt_target,'maturity'),what);
                    old.gamma_difftrt_target = rmfield(old.gamma_difftrt_target,{'version','maturity'});
                    s.gamma_difftrt_target = rmfield(s.gamma_difftrt_target,'version');
                    old = rmfield(old,'design_note');
                    s = rmfield(s,{'design_note','gamma_difftrt_label'});
                    %One row of the variance components had an unfinished label.
                    suffix = '; population-marginal surface)';
                    if strcmp(calls(k).label,'summary, analysis 15, typical person')
                        suffix = '; typical-person surface)';
                    end
                    stem = 'Residual difference variance at z = 0 (';
                    for st = 1:numel(s.strata)
                        row = strcmp(s.strata(st).varcomp.symbol,'sigma^2_pto,e_delta(0)');
                        t.assertEqual(nnz(row),1,what);
                        t.verifyEqual(s.strata(st).varcomp.component{row},[stem 'observed score' suffix],what);
                        t.verifyEqual(old.strata(st).varcomp.component{row},[stem suffix],what);
                        s.strata(st).varcomp.component(row) = old.strata(st).varcomp.component(row);
                    end
                else
                    t.verifyFalse(isfield(s,'gamma_difftrt_label'),what);
                end
                before{k}{1} = old;
                after{k}{1} = s;
            end
            for k = 1:numel(calls)
                t.verifyTrue(isequaln(before{k},after{k}), ...
                    sprintf('default call changed: %s',calls(k).label));
            end
        end

    end
end

%=========================================================================
%Verification helpers

function E = localExpectedLabel(analysis)
%An empty shipped label table requires neither hashing nor a gate evaluation.
applicable = struct('applicable',true,'status','not_assigned', ...
    'label','','table_label','','reasons',{cell(1,0)});
if strcmp(analysis,'ic_diff_dynrel_sserrvar_trt')
    E = struct('result_analysis',16,'analysis15',applicable,'analysis16',applicable);
else
    na = applicable;
    na.applicable = false;
    na.status = 'not_applicable';
    E = struct('result_analysis',15,'analysis15',applicable,'analysis16',na);
end
end

function localVerifyLabel(t,L,E,what)
%Every pinned part of the resolved label.
t.verifyEqual(L.schema,1,what);
t.verifyTrue(L.applicable,what);
t.verifyEqual(L.result_analysis,E.result_analysis,what);
t.verifyEqual(L.table_source,'shipped',what);
t.verifyEmpty(L.test_seams,what);
t.verifyEmpty(L.reasons,what);
t.verifyEmpty(L.errors,what);
t.verifyEqual(L.gate_calls,0,what);
t.verifyFalse(L.certificates.checked,[what ': nothing is hashed']);
for name = {'analysis15','analysis16'}
    A = L.(name{1});
    X = E.(name{1});
    ctx = [what ', ' name{1}];
    t.verifyEqual(A.applicable,X.applicable,ctx);
    t.verifyEqual(A.status,X.status,ctx);
    t.verifyEqual(A.label,X.label,ctx);
    t.verifyEqual(A.table_label,X.table_label,ctx);
    t.verifyEqual(reshape(A.reasons,1,[]),reshape(X.reasons,1,[]),ctx);
    t.verifyEqual(A.text,'',ctx);
    t.verifyEmpty(A.numerically_qualified,ctx);
    t.verifyEqual(A.qualification_source,'not_evaluated',ctx);
end
end

function localVerifyRecords(t,Q,S,s,reltype,ndim,subject,ctx)
%Counts, settings and the record-by-record comparison with the stored summary.
st = S{reltype}.strata(s);
q = Q.quantities;
ncorner = 2^ndim;
nsub = 0;
if subject; nsub = height(st.ssrel_table); end
%3 types x (reference + corners) x 4 surface quantities, one residual SD per
%profile, one record per table row, six per participant.
t.verifyNumElements(q,3*(1+ncorner)*4 + (1+ncorner) + height(st.varcomp) + 6*nsub,ctx);
t.verifyEqual(numel(unique({q.name})),numel(q),[ctx ': names are not unique']);
t.verifyEqual(Q.nocc,st.nocc,ctx);
t.verifyEqual(Q.obs_ev,st.obs_ev,ctx);
t.verifyEqual(Q.z1,st.z1,ctx);
t.verifyEqual(Q.surface_target,S{reltype}.surface_target,ctx);
for r = 1:numel(q)
    name = [ctx ': ' q(r).name];
    t.verifyTrue(iscolumn(q(r).draws) && numel(q(r).draws) == Q.ndraws,[name ': draws shape']);
    red = [q(r).pt q(r).ll q(r).ul];
    [e,found] = localStored(S,s,q(r),reltype);
    t.verifyEqual(found,any(q(r).has_printed),[name ': comparator existence']);
    if found
        m = ~isnan(e);
        t.verifyTrue(isequal(red(m),e(m)),sprintf('%s: reduction [%s] differs from stored [%s]', ...
            name,num2str(red(m),17),num2str(e(m),17)));
    end
end
end

function [e,found] = localStored(S,s,q,reltype)
%The number a summary stores for record q, located independently of the
%driver: by the moderator values for surface records, by symbol for table rows,
%and by identifier for participants. found is false where nothing is stored
%(a reference profile that is not a grid node). S holds one summary per
%coefficient type (CE, CS, CES).
rtags = {'CE','CS','CES'};
parts = strsplit(q.name,'.');
e = nan(1,3);
found = false;
switch parts{1}
    case 'surface'
        if numel(parts) == 4
            st = S{strcmp(rtags,parts{2})}.strata(s);
            field = parts{4};
        else
            st = S{reltype}.strata(s);
            field = 'sige';
        end
        i = find(st.z1 == q.z(1),1);
        if numel(q.z) == 2
            j = find(st.z2 == q.z(2),1);
        else
            j = 1;
        end
        if isempty(i) || isempty(j); return; end
        found = true;
        at = @(M) M(sub2ind(size(M),i,j));
        if numel(q.z) == 1; at = @(M) M(i); end
        if strcmp(field,'sige')
            e = [at(st.sige_pt) NaN NaN];
        else
            F = st.(field);
            e = [at(F.pt) at(F.ll) at(F.ul)];
        end
    case 'varcomp'
        T = S{reltype}.strata(s).varcomp;
        row = strcmp(T.symbol,extractAfter(q.name,'varcomp.'));
        if nnz(row) ~= 1; return; end
        found = true;
        e = [T.estimate(row) T.ci_lower(row) T.ci_upper(row)];
    case 'participant'
        P = S{reltype}.strata(s).ssrel_table;
        row = string(P.id) == parts{2};
        if nnz(row) ~= 1; return; end
        stems = struct('G','gen','D','dep','ICCg','iccg','ICCd','iccd', ...
            'SEMg','sem_gen','SEMd','sem_dep');
        stem = stems.(parts{3});
        found = true;
        e = [P.([stem '_pt'])(row) P.([stem '_ll'])(row) P.([stem '_ul'])(row)];
end
end

function S = localSummaries(REL,sel)
%Default summaries (no 'return_draws'), one per coefficient type.
S = cell(1,3);
for k = 1:3
    S{k} = psyrat_dynrel_summary(REL,'CI',localGet(sel,'CI',.95), ...
        'ngrid',localGet(sel,'ngrid',25),'obs',localGet(sel,'obs',[]), ...
        'nocc',localGet(sel,'nocc',[]),'reltype',k, ...
        'surface_target',localGet(sel,'surface_target',[]));
end
end

function v = localGet(sel,name,default)
if isfield(sel,name); v = sel.(name); else; v = default; end
end

function R = localOneDraw(REL,k)
%The same result with every per-draw array cut down to draw k.
R = REL;
for f = localDrawFields()
    for s = 1:numel(R.out.(f{1}))
        c = R.out.(f{1}){s};
        R.out.(f{1}){s} = c(k,:,:);
    end
end
end

function f = localDrawFields()
f = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id','sd_trl','sd_occ', ...
    'sd_tid','sd_oid','sd_to','cor_t','cor_o','cor_pt','cor_po','cor_ot', ...
    'er_var_ss1','er_var_ss2'};
end

function args = localArgs(REL,s,nocc,reltype,ci)
%Calculator arguments for stratum s, built as psyrat_dynrel_summary builds them.
f = @(name) cell2mat(REL.out.(name){s});
args = {'b',f('b'),'b_sigma',f('b_sigma'),'b_dim',f('b_dim'),'b_sigma_dim',f('b_sigma_dim'), ...
    'sd_id',f('sd_id'),'cor_id',f('cor_id'),'sd_trl',f('sd_trl'),'sd_occ',f('sd_occ'), ...
    'sd_tid',f('sd_tid'),'sd_oid',f('sd_oid'),'sd_to',f('sd_to'), ...
    'cor_t',f('cor_t'),'cor_o',f('cor_o'),'cor_pt',f('cor_pt'),'cor_po',f('cor_po'), ...
    'cor_ot',f('cor_ot'),'ndim',REL.ndim,'nocc',nocc,'reltype',reltype,'CI',ci};
end

function args = localDrop(args,names)
%Remove name-value pairs.
keep = true(size(args));
for k = 1:2:numel(args)
    if any(strcmp(args{k},names)); keep([k k+1]) = false; end
end
args = args(keep);
end

function localCall(fn,nout,args)
%Call fn with nout outputs (verifyError needs a handle that requests them).
out = cell(1,nout);
[out{:}] = feval(fn,args{:});
end

function outs = localRunCalls(calls)
%Run each call by name (feval resolves the name on the current path, so the
%same list runs the working-tree and the committed files).
outs = cell(1,numel(calls));
for k = 1:numel(calls)
    o = cell(1,calls(k).nout);
    [o{:}] = feval(calls(k).fn,calls(k).args{:});
    outs{k} = o;
end
end

function localRemoveCopies(tmp,names)
if contains(path,tmp); rmpath(tmp); end
clear(names{:});
if isfolder(tmp); rmdir(tmp,'s'); end
end

function calls = localDefaultCalls()
%Default calls (no new output, no new option) of every changed function, on
%the analysis 15/16 paths and on the analysis-20 and harmonic paths that share
%two of the calculators.
calls = struct('label',{},'fn',{},'nout',{},'args',{});
add = @(calls,label,fn,nout,args) [calls, struct('label',label,'fn',fn,'nout',nout,'args',{args})];
REL15 = localGammaRel(false,1);
REL16 = localGammaRel(true,2);
REL20 = local20REL();
calls = add(calls,'summary, analysis 15, one moderator','psyrat_dynrel_summary',1, ...
    {REL15,'ngrid',4,'nocc',4,'reltype',1});
calls = add(calls,'summary, analysis 15, typical person','psyrat_dynrel_summary',1, ...
    {REL15,'ngrid',3,'surface_target','typical_person','CI',.9});
calls = add(calls,'summary, analysis 16, two moderators','psyrat_dynrel_summary',1, ...
    {REL16,'ngrid',3,'nocc','observed','reltype',2});
calls = add(calls,'summary, analysis 20','psyrat_dynrel_summary',1,{REL20,'CI',.95,'ngrid',4});
calls = add(calls,'summary, analysis 20, equivalence only','psyrat_dynrel_summary',1, ...
    {REL20,'CI',.95,'ngrid',4,'reltype',1});

args15 = localArgs(REL15,1,4,3,.95);
calls = add(calls,'nonconcurrent surface','psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls',1, ...
    [args15,{'z1',[-1 0 1],'obs',[3 7]}]);
calls = add(calls,'stable base surface','psyrat_rel_diffdynrel_trt_gamma_ls',1, ...
    [args15,{'z1',[-1 0 1],'obs',[3 7],'count_rule','nested_shared_trials'}]);
a20 = local20Args();
surf20 = [localDrop(a20,{'er_ss1','er_ss2','mu_ss1','mu_ss2','idtable'}),{'z1',[-1 0 1],'obs',20}];
calls = add(calls,'analysis-20 surface','psyrat_rel_diffdynrel_trt_gamma_ls',1,surf20);
calls = add(calls,'harmonic surface without rho','psyrat_rel_diffdynrel_trt_gamma_ls',1, ...
    localDrop(surf20,{'rho'}));
calls = add(calls,'analysis-20 participants','psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls',3,a20);

args16 = [localArgs(REL16,1,4,2,.9),{'er_ss1',cell2mat(REL16.out.er_var_ss1{1}), ...
    'er_ss2',cell2mat(REL16.out.er_var_ss2{1}),'idtable',REL16.out.ssinfo{1}}];
calls = add(calls,'analysis-16 participants','psyrat_ssrel_diffdynrel_trt_gamma_ls',2,args16);
calls = add(calls,'stable participants through the shared kernel', ...
    'psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls',3,[args16,{'rho',zeros(7,1), ...
    'mu_ss1',zeros(7,3),'mu_ss2',zeros(7,3),'count_rule','nested_shared_trials'}]);

R = 0.1 + (1:7)'*(1:7)/50;
components = struct('raw',R,'projected',R/3);
for k = 1:3
    calls = add(calls,sprintf('metrics, reltype %d',k),'psyrat_gamma_difftrt_metrics',2, ...
        {components,k,.9});
end
end

%=========================================================================
%Fixtures

function REL = localGammaRel(subject,ndim,off)
%A Gamma 15 (subject false) or 16 (subject true) result with two strata, in the
%REL.out layout of TestGammaDynamicTwoFacetSummary's fixture. Every per-draw
%value moves with 'off' (one entry per draw, each in [-1,1]), and the strata
%differ. By default there are seven draws whose order is neither sorted nor
%symmetric. Stratum 1's axes do not contain zero (the reference profile has no
%stored number there); stratum 2's do.
if nargin < 3
    off = [0.3; -0.7; 1.0; -0.2; 0.55; -1.0; 0.1];
end
off = off(:);
n = numel(off);
REL = struct('analysis','ic_diff_dynrel_trt','family','gamma','gammascale',2,'ndim',ndim);
if subject; REL.analysis = 'ic_diff_dynrel_sserrvar_trt'; end
if ndim == 1
    REL.dim_names = {'dim1'};
else
    REL.dim_names = {'dim1','dim2'};
end
kdim = 2*(2*ndim-1);
mslope = [0.10 -0.05 0.06 0.04 -0.03 0.02];
sslope = [0.08 -0.02 0.05 -0.04 0.03 0.01];
dimz = {[-1.3 -0.8; 0.2 0.5; 1.1 1.4], [-1 -1; 0 0; 1 1]};
REL.out = struct();
for f = localDrawFields()
    REL.out.(f{1}) = cell(1,2);
end
for s = 1:2
    h = 0.1*(s-1);
    v = struct();
    v.b = [1.2+0.05*off+h, 1.0-0.04*off];
    v.b_sigma = [-0.3+0.03*off, -0.1-0.02*off+h];
    v.b_dim = repmat(mslope(1:kdim),n,1) + 0.01*off*(1:kdim);
    v.b_sigma_dim = repmat(sslope(1:kdim),n,1) + 0.005*off*(1:kdim);
    v.sd_id = [0.25+h 0.30 0.35 0.40] + 0.02*off;
    v.sd_trl = [0.10 0.12] + 0.01*off;
    v.sd_occ = [0.15 0.18] + 0.01*off;
    v.sd_tid = [0.08 0.07] + 0.005*off;
    v.sd_oid = [0.09 0.10] + 0.005*off;
    v.sd_to = [0.05 0.06] + 0.004*off;
    v.cor_t = 0.30 + 0.05*off;
    v.cor_o = 0.20 + 0.05*off;
    v.cor_pt = 0.15 + 0.03*off;
    v.cor_po = -0.10 + 0.03*off;
    v.cor_ot = 0.25 + 0.04*off;
    %Person correlations: unit diagonal, small off-diagonals, so each draw is
    %strictly diagonally dominant and therefore a valid correlation matrix.
    corid = zeros(n,4,4);
    for q = 1:n
        C = zeros(4);
        C(1,2) = 0.40 + 0.05*off(q);
        C(1,3) = 0.10 + 0.02*off(q);
        C(2,4) = -0.10 + 0.02*off(q);
        C(3,4) = 0.20 + 0.05*off(q);
        corid(q,:,:) = C + C' + eye(4);
    end
    v.cor_id = corid;
    v.er_var_ss1 = [-0.4 -0.3 -0.2] + 0.02*off;
    v.er_var_ss2 = [-0.2 -0.1 0.0] - 0.02*off + h;
    for f = localDrawFields()
        REL.out.(f{1}){s} = num2cell(v.(f{1}));
    end
    z = dimz{s}(:,1:ndim);
    REL.out.dimz{s} = z;
    T = table([30;10;20],[2;3;1],z(:,1),'VariableNames',{'id','id2','z1'});
    if ndim == 2; T.z2 = z(:,2); end
    T.trls1 = [3;4;5]; T.trls2 = [7;8;9]; T.trls = [5;6;7];
    T.occs1 = 4*ones(3,1); T.occs2 = 4*ones(3,1);
    REL.out.ssinfo{s} = T;
end
REL.out.labels = {'G1','G2'};
REL.out.glabels = {'G1','G2'};
REL.out.elabels = {'A';'B'};
REL.out.ntrials = [5 6];
REL.out.ntrials_ev = [3 4; 7 8];
REL.out.nocc = [4 3];
end

function a = local20Args()
%Condensed copy of TestModularCutCopulaTrtReliability's localSyntheticArgs: an
%analysis-20 participant call (concurrent, rho = 0.3).
n = 6; nsub = 3;
step = @(v) v + (0:n-1)'*(v/40);
rep = @(v) repmat(v,1,nsub) + (0:nsub-1)*0.01;
corid = repmat(reshape(eye(4),1,4,4),n,1,1);
corid(:,1,2) = 0.45; corid(:,2,1) = 0.45;
ssinfo = table((1:nsub)',(1:nsub)',linspace(-1,1,nsub)', ...
    repmat(20,nsub,1),repmat(20,nsub,1),repmat(20,nsub,1), ...
    repmat(2,nsub,1),repmat(2,nsub,1), ...
    'VariableNames',{'id','id2','z1','trls1','trls2','trls','occs1','occs2'});
a = {'b',[step(1.62) step(1.44)],'b_sigma',[step(-0.5) step(-0.62)], ...
    'b_dim',[step(0.10) step(0.08)],'b_sigma_dim',[step(-0.05) step(-0.04)], ...
    'sd_id',[step(0.301) step(0.283) step(0.201) step(0.184)], ...
    'sd_trl',[step(0.121) step(0.113)],'sd_occ',[step(0.104) step(0.096)], ...
    'sd_tid',[step(0.093) step(0.086)],'sd_oid',[step(0.082) step(0.074)], ...
    'sd_to',[step(0.061) step(0.052)],'cor_id',corid, ...
    'cor_t',step(0.31),'cor_o',step(0.24),'cor_pt',step(0.19), ...
    'cor_po',step(-0.14),'cor_ot',step(0.27), ...
    'er_ss1',rep(step(-0.5)),'er_ss2',rep(step(-0.62)), ...
    'mu_ss1',rep(step(1.62)),'mu_ss2',rep(step(1.44)), ...
    'rho',0.3*ones(n,1),'idtable',ssinfo,'ndim',1, ...
    'reltype',3,'nocc',2,'CI',.95};
end

function REL = local20REL()
%Condensed copy of TestModularCutCopulaTrtReliability's localFakeTwofacetREL:
%a minimal analysis-20 gamma result in the case-20 REL.out layout.
n = 8; nsub = 3;
step = @(v) v + (0:n-1)'*(v/40);
rep = @(v) repmat(v,1,nsub) + (0:nsub-1)*0.01;
corid = repmat(reshape(eye(4),1,4,4),n,1,1);
corid(:,1,2) = 0.45; corid(:,2,1) = 0.45;
REL = struct('analysis','ic_diff_dynrel_sserrvar_trt_rescor','family','gamma', ...
    'gammascale',2,'ndim',1);
REL.dim_names = {'dim1'};
REL.out = struct();
REL.out.labels = {'none'};
REL.out.b           = {num2cell([step(1.62) step(1.44)])};
REL.out.b_sigma     = {num2cell([step(-0.5) step(-0.62)])};
REL.out.b_dim       = {num2cell([step(0.10) step(0.08)])};
REL.out.b_sigma_dim = {num2cell([step(-0.05) step(-0.04)])};
REL.out.sd_id       = {num2cell([step(0.301) step(0.283) step(0.201) step(0.184)])};
REL.out.cor_id      = {num2cell(corid)};
REL.out.sd_trl      = {num2cell([step(0.121) step(0.113)])};
REL.out.sd_occ      = {num2cell([step(0.104) step(0.096)])};
REL.out.sd_tid      = {num2cell([step(0.093) step(0.086)])};
REL.out.sd_oid      = {num2cell([step(0.082) step(0.074)])};
REL.out.sd_to       = {num2cell([step(0.061) step(0.052)])};
REL.out.cor_t       = {num2cell(step(0.31))};
REL.out.cor_o       = {num2cell(step(0.24))};
REL.out.cor_pt      = {num2cell(step(0.19))};
REL.out.cor_po      = {num2cell(step(-0.14))};
REL.out.cor_ot      = {num2cell(step(0.27))};
REL.out.mu_ss1      = {num2cell(rep(step(1.62)))};
REL.out.mu_ss2      = {num2cell(rep(step(1.44)))};
REL.out.er_var_ss1  = {num2cell(rep(step(-0.5)))};
REL.out.er_var_ss2  = {num2cell(rep(step(-0.62)))};
REL.out.copula      = {struct('sel',(1:2:n)', ...
    'rho_e',0.30 + (0:numel(1:2:n)-1)'*0.01, ...
    'labels',struct( ...
        'inference_framework','modular_cut_two_stage_gamma_margins_gaussian_copula_v1', ...
        'copula_feedback_to_margins',false, ...
        'joint_posterior_status','not_a_full_joint_bayesian_posterior'))};
REL.out.ssinfo      = {table((1:nsub)',(1:nsub)',linspace(-1,1,nsub)', ...
    repmat(20,nsub,1),repmat(20,nsub,1),repmat(20,nsub,1), ...
    repmat(2,nsub,1),repmat(2,nsub,1), ...
    'VariableNames',{'id','id2','z1','trls1','trls2','trls','occs1','occs2'})};
REL.out.dimz     = {linspace(-1,1,nsub)'};
REL.out.ntrials  = 20;
REL.out.nocc     = 2;
REL.out.elabels  = {'e1';'e2'};
REL.out.glabels  = {'none'};
end
