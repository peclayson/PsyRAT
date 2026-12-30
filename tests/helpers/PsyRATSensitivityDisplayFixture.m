classdef PsyRATSensitivityDisplayFixture
    %PSYRATSENSITIVITYDISPLAYFIXTURE Tables, records, counting doubles and readers
    %for TestGammaDifftrtSensitivityDisplay (unit 10b of the Gamma 15/16 release
    %work: the prior-sensitivity table and the fit qualification on screen, in
    %the viewer's exports and in psyrat_report).
    %
    %SENSITIVITY TABLES. sensitivityTable(kind) returns a struct in the documented layout
    %of psyrat_gamma_difftrt_sensitivity_table's output (its header, "OUTPUT"),
    %written out here field by field, with numbers chosen so that no two
    %cells agree and none is round (so a lost digit or a swapped cell shows).
    %The display reads only documented fields, so a hand-built table tests the
    %display of every status, including 'completed', without a fit. Kinds:
    %  'completed'       all seven rows and all fifteen cells available
    %  'mixed'           status completed; row 3 unavailable (kish_low); row 7
    %                    unavailable (kish_low, weight_khat_high); in row 2 the
    %                    fourth cell unavailable (ess_endpoint_low,
    %                    influence_khat_high) next to fourteen available
    %                    cells; in row 5 the eleventh (mcse_rel_sd_high)
    %  'test_override'   'mixed' with the test-seam status
    %  'record_missing', 'record_stale', 'not_applicable', 'unavailable'
    %                    seven blank rows, as the table function returns them
    %                    for those statuses (local_blank_rows)
    %  'stale_with_numbers'
    %                    a DEFECTIVE table: status record_stale but rows and
    %                    cells holding numbers, so a display that trusts the
    %                    rows instead of the status shows them
    %
    %QUALIFICATION RECORDS. withQualification(rel,kind) adds the three records
    %psyrat_gamma_difftrt_finalize stores under rel.out.conv, in its
    %documented layout (finalize header; gate header, "OUTPUT"): 'pass', 'fail2'
    %(R-hat failed for 3 quantities and tail ESS for 1, in stratum 1),
    %'refit' (three fits, stopped at the refit limit), 'legacy' (none of
    %the three records, and a converged early check, so that a display that
    %reads the early check as the gate says "passed"), 'fail_nodraws' ('fail2'
    %plus one quantity that failed with no draws: every criterion column
    %'unavailable', reason draws_unavailable), and four runs that are NOT
    %qualified although every stratum's gate passed (M1 of the round-1
    %review): 'early_failed' (early check failed; no sampler criterion
    %failed), 'final_category' (final_fit_category_not_passed),
    %'a15_not_passed' (analysis 16: its gate passed, the analysis-15 gate of
    %the same record did not) and 'finalize_error'.
    %Every kind except 'legacy' also stores a certificate record
    %(out.gamma_difftrt_certificate) that BELONGS to the result as built: the
    %fingerprint of every stratum's b draws (psyrat_gamma_difftrt_chainorder,
    %the function the capture uses), the installed summary certificate, and
    %the digest of the gate's non-draw inputs, taken last. Apply
    %withQualification LAST: a later change of an input makes the record
    %stale, which is what staleRecord(rel,how) does on purpose ('draws',
    %'summary', 'inputs', 'no_certificate', 'selection').
    %
    %A REAL RECORD. finalizedResult(root,subject) builds the gate fixture as
    %a shipped fit leaves it and runs the REAL gate and the REAL
    %psyrat_gamma_difftrt_finalize, as unit 9's
    %testFinalizeStoresTheCertificateAndTheSensitivityRecords does
    %(tests/TestGammaDifftrtCertificate.m, localAsShippedFit and
    %localFinalize, copied here because they are local functions there).
    %It needs the bundled MatlabStan and MatlabProcessManager on the path.
    %
    %COUNTING DOUBLES. install() writes five doubles, each in its own folder,
    %first on the path. THREE OF THEM SHADOW FILES OF THE SUMMARY CLOSURE
    %(psyrat_gamma_difftrt_sensitivity_table, psyrat_gamma_difftrt_sensitivity,
    %psyrat_gamma_difftrt_gate): while they are installed the certificate's
    %shadow check makes the installed summary certificate unavailable, and a
    %stored qualification record reads summary_certificate_unavailable (run
    %u10b-det-b). Install them only after a viewer has built (and cached) its
    %stored-record check, or not at all in a test of a stored qualification.
    %  psyrat_gamma_difftrt_sensitivity_table  logs (analysis, stratum,
    %      selection); in 'forward' mode calls the real function and logs its
    %      output; in 'script' mode returns the planted table of that stratum
    %  psyrat_gamma_difftrt_sensitivity  counts RECORD computations (a first
    %      argument that is not text; service calls such as 'policy_numbers'
    %      are not counted) and forwards
    %  psyrat_gamma_difftrt_gate  counts gate evaluations and forwards
    %  psyrat_gamma_difftrt_sensitivity_rows, psyrat_gamma_difftrt_gate_lines
    %      count calls and forward (zero calls for a design they must not
    %      reach)
    %Each forwarding double takes its own folder off the path for the call
    %(the G110WorkbookHarness writer-seam pattern), so a double never calls
    %itself; separate folders keep the other doubles active meanwhile. The
    %log is appdata of the root object (LogKey).
    %
    %READERS. readBack(file) returns the header lines and the data records of
    %a saved table: an XLSX file through readcell, a CSV file through
    %G107ExportFixtures.parseCsv (an independent RFC 4180 reader). The data
    %start at the record whose first two fields are 'Stratum' and 'PriorRow'.

    properties (Constant)
        LogKey = 'PsyRATU10bLog'
        Columns = {'Stratum','PriorRow','Prior','Quantity','Description','Mean','CILower', ...
            'CIUpper','Status','Reason','KishFraction','WeightK','MCSE','ESSLower', ...
            'ESSUpper','InfluenceK'}
        PriorLabels = {'half-normal(0, 0.15)','half-Student-t(3, 0, 0.5)', ...
            'half-Student-t(3, 0, 0.35)','half-Student-t(3, 0, 0.1)','half-normal(0, 0.25)', ...
            'half-normal(0, 0.1)','half-normal(0, 0.05)'}
    end

    methods (Static)

        % ------------------------------------------------------ tables

        function T = sensitivityTable(kind)
            P = psyrat_gamma_difftrt_policy();
            q = P.sensitivity.quantities;
            T = struct('schema','psyrat_gamma_difftrt_sensitivity_table/1', ...
                'status','completed','complete',true,'reasons',{{}}, ...
                'analysis','ic_diff_dynrel_trt','stratum',1, ...
                'selection',struct('CI',0.95,'obs_ev',[3 7],'nocc',1, ...
                'surface_target','population_marginal'), ...
                'quantities',rmfield(q,setdiff(fieldnames(q),{'name','class','reltype'})), ...
                'rows',[],'policy_version',P.version, ...
                'record_schema','psyrat_gamma_difftrt_sensitivity_record/1', ...
                'closure_hash_verified',false,'fitted_redraw_comparison_descriptive',[], ...
                'fit_qualification_present',false,'fit_qualification_as_stored',[]);
            labels = PsyRATSensitivityDisplayFixture.PriorLabels;
            rows = repmat(PsyRATSensitivityDisplayFixture.emptyRow(),1,7);
            for j = 1:7
                r = rows(j);
                r.label = labels{j};
                if j == 1
                    r.role = 'fitted';
                    r.identical_to_fitted = true;
                    r.kish_fraction = 1;
                    r.weight_khat = NaN;
                else
                    r.role = 'alternative';
                    r.kish_fraction = 0.5 + j/100;
                    r.weight_khat = 0.2 + j/50;
                end
                r.available = true;
                cells = repmat(PsyRATSensitivityDisplayFixture.emptyCell(),1,numel(q));
                for c = 1:numel(q)
                    v = PsyRATSensitivityDisplayFixture.value(j,c);
                    cl = cells(c);
                    cl.name = q(c).name;
                    cl.class = q(c).class;
                    cl.estimate = v;
                    cl.printed = v;
                    cl.available = true;
                    cl.sd = 0.02 + c/9973;
                    cl.mcse = 1e-3*(1 + c/17);
                    cl.ess_lower = 1500 + 10*c + j;
                    cl.ess_upper = 1600 + c + j/3;
                    cl.khat_influence = 0.1 + c/100;
                    cells(c) = cl;
                end
                r.cells = cells;
                rows(j) = r;
            end
            T.rows = rows;
            switch kind
                case 'completed'
                case {'mixed','test_override'}
                    T.rows(3) = PsyRATSensitivityDisplayFixture.unavailableRow(T.rows(3),{'kish_low'});
                    T.rows(3).kish_fraction = 0.043;
                    T.rows(7) = PsyRATSensitivityDisplayFixture.unavailableRow(T.rows(7), ...
                        {'kish_low','weight_khat_high'});
                    T.rows(7).kish_fraction = 0.021;
                    T.rows(7).weight_khat = 0.83;
                    T.rows(2).cells(4) = PsyRATSensitivityDisplayFixture.unavailableCell( ...
                        T.rows(2).cells(4),{'ess_endpoint_low','influence_khat_high'});
                    T.rows(2).cells(4).ess_lower = 812.25;
                    T.rows(2).cells(4).khat_influence = 0.61;
                    T.rows(5).cells(11) = PsyRATSensitivityDisplayFixture.unavailableCell( ...
                        T.rows(5).cells(11),{'mcse_rel_sd_high'});
                    if strcmp(kind,'test_override')
                        T.status = 'test_override';
                        T.complete = false;
                        T.reasons = {'test_override'};
                    end
                case 'stale_with_numbers'
                    T.status = 'record_stale';
                    T.complete = false;
                    T.reasons = {'record_stale:seed'};
                case {'record_missing','record_stale','not_applicable','unavailable'}
                    reasons = struct('record_missing',{{'record_missing'}}, ...
                        'record_stale',{{'record_stale:seed'}}, ...
                        'not_applicable',{{'fitted_occasion_levels:3'}}, ...
                        'unavailable',{{'seam_not_ok:summary'}});
                    T.status = kind;
                    T.complete = false;
                    T.reasons = reasons.(kind);
                    T.selection = [];
                    for j = 1:7
                        r = T.rows(j);
                        r.available = false;
                        r.reasons = {strjoin(T.reasons,',')};
                        r.text = ['not estimable by reweighting (' r.reasons{1} ')'];
                        r.cells = [];
                        r.kish_fraction = NaN;
                        r.weight_khat = NaN;
                        T.rows(j) = r;
                    end
                otherwise
                    error('PsyRATSensitivityDisplayFixture:kind','Unknown kind %s.',kind);
            end
        end

        function v = value(j,c)
            %[mean lower upper] of row j, cell c: distinct, not round.
            m = 0.4 + j/97 + c/1013;
            v = [m, m - 0.05 - c/7919, m + 0.06 + j/7907];
        end

        function r = emptyRow()
            r = struct('label','','role','','prior',[],'identical_to_fitted',false, ...
                'available',false,'reasons',{{}},'text','','kish_ess',NaN,'kish_fraction',NaN, ...
                'weight_khat',NaN,'weights_constant',false,'mean_weight',NaN, ...
                'c_quadrature',true,'c_kish',true,'c_weight_khat',true,'cells',[]);
        end

        function c = emptyCell()
            c = struct('name','','class','','estimate',[NaN NaN NaN],'printed',[NaN NaN NaN], ...
                'available',false,'reasons',{{}},'text','','sd',NaN,'mcse',NaN, ...
                'ess_lower',NaN,'ess_upper',NaN,'fraction_lower',NaN,'fraction_upper',NaN, ...
                'se_fraction_lower',NaN,'se_fraction_upper',NaN,'khat_influence',NaN, ...
                'khat_class','unavailable','c_mcse',true,'c_ess_lower',true, ...
                'c_ess_upper',true,'c_khat',true,'draws',[],'weights',[]);
        end

        function r = unavailableRow(r,reasons)
            r.available = false;
            r.reasons = reasons;
            r.text = ['not estimable by reweighting (' strjoin(reasons,', ') ')'];
            r.cells = [];
        end

        function c = unavailableCell(c,reasons)
            %The table keeps the numbers in estimate and blanks printed.
            c.available = false;
            c.reasons = reasons;
            c.text = ['not estimable by reweighting (' strjoin(reasons,', ') ')'];
            c.printed = [NaN NaN NaN];
        end

        % ------------------------------------------------- qualification

        function rel = withQualification(rel,kind,marknames)
            %The three stored records of finalize (see the class help).
            %UNIT 10c, GATE RECORD SCHEMA 2 (owner rulings of 2026-11-20;
            %psyrat_gamma_difftrt_gate, "WHAT CHANGED IN THE RECORD WITH
            %SCHEMA 2"). Two kinds build a schema-2 record (G.schema 2, the
            %quantity columns not_certified and khat, the sampler fields
            %c_frozen, lp_longest_repeat_run and lp_frozen_run_min):
            %  'pass_marked'  the gate passed with two quantities in the state
            %                 'mean_not_certified': MARKNAMES{1} with an
            %                 estimated k of 0.73 (khat_high) and MARKNAMES{2}
            %                 whose k is not estimable (khat_unavailable);
            %                 default names varcomp.q5 and varcomp.q6. A name
            %                 replaces the name of a passing row, so a test can
            %                 mark a quantity the result's tables display.
            %  'frozen'       two fits: fit 1 refitted for allowed reasons, fit
            %                 2 failed on a frozen chain (longest runs 3, 12, 2
            %                 and 4 at a cutoff of 10), category failed_frozen,
            %                 decision stop (frozen_chain).
            %  'fail_marked'  (unit 10c round 2) the gate FAILED (R-hat, rows 1
            %                 to 3 of stratum 1, a refit declined) and one
            %                 quantity, MARKNAMES{1} (default varcomp.q5), is in
            %                 the state 'mean_not_certified' with k 0.73.
            %  'unqualified_marked' (round 4) the gate PASSED with one marked
            %                 quantity, MARKNAMES{1} (k 0.73), but the run is
            %                 NOT qualified: the early convergence check
            %                 failed (code early_check_failed; the run
            %                 stopped for it), at the default selection.
            %MARKNAMES may instead be a struct array (name, kind, khat,
            %stratum): the marks exactly, in any stratum.
            %AS THE REAL GATE RECORDS THEM (round 2, ruling 5): a participant
            %row ('participant.<kind>.<id>.<q>') belongs to analysis 16 only
            %(in15 false); each analysis's mean_not_certified counts the rows
            %of its own set (count), at each coefficient kind (count_at_kind:
            %the marked rows that do not depend on the kind plus the
            %participant rows of that kind) and n_participant_rows; the
            %stored qualification keeps count, count_at_kind and the names,
            %each preceded by its stratum, as psyrat_gamma_difftrt_finalize
            %does.
            %Every other kind builds a schema-1 record, as before.
            if nargin < 3 || isempty(marknames)
                marknames = {'varcomp.q5','varcomp.q6'};
            end
            schema2 = any(strcmp(kind,{'pass_marked','frozen','fail_marked','unqualified_marked'}));
            if strcmp(kind,'legacy')
                rel.out.conv = struct('converged',1,'ndivergent',0);
                return
            end
            is16 = strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt');
            nstrata = numel(rel.out.labels);
            A = struct('applicable',true,'gate_passed',true,'gate_status','passed', ...
                'gate_evaluable',true,'qualified',true,'codes',{{}},'reasons',{{}});
            A16 = A;
            if ~is16
                A16 = struct('applicable',false,'gate_passed',false,'gate_status','not_applicable', ...
                    'gate_evaluable',false,'qualified',false,'codes',{{'not_applicable'}}, ...
                    'reasons',{{'not_applicable'}});
            end
            Q = struct('schema',1,'policy_version',1,'analysis',rel.analysis, ...
                'driving_analysis',15 + is16,'selection',struct('CI',0.95,'obs',[],'nocc',[]), ...
                'qualified',true,'analysis15',A,'analysis16',A16,'early_check_passed',true, ...
                'n_fits',1,'n_refits',0,'refitted',false,'final_decision','accept', ...
                'final_decision_reason','gate_passed','setting_source','shipped', ...
                'sampler_matches_shipped',true,'sampler_mismatches',{{}}, ...
                'dev_inputs',struct(),'priors_default',true,'label_preconditions_met',true, ...
                'label_precluded_by',{{}},'errors',{{}});
            G = struct('schema',1 + schema2,'strata',[]);
            marks = struct('name',{},'kind',{},'khat',{},'stratum',{});
            if isstruct(marknames) && any(strcmp(kind,{'pass_marked','fail_marked'}))
                marks = marknames;
            elseif strcmp(kind,'pass_marked')
                marks = struct('name',marknames(1:2),'kind',{'khat_high','khat_unavailable'}, ...
                    'khat',{0.73,NaN},'stratum',{1,1});
            elseif any(strcmp(kind,{'fail_marked','unqualified_marked'}))
                marks = struct('name',marknames(1),'kind','khat_high','khat',0.73,'stratum',1);
            end
            failR = []; failT = []; failOwn = [];
            if any(strcmp(kind,{'fail2','refit','fail_nodraws'}))
                failR = 1:3;
                failT = 4;
            end
            if strcmp(kind,'fail_marked')
                failR = 1:3;
            end
            if strcmp(kind,'fail_nodraws')
                failOwn = 5;
            end
            for s = 1:nstrata
                fr = []; ft = []; fo = [];
                if s == 1
                    fr = failR; ft = failT; fo = failOwn;
                end
                st = struct();
                st.label = rel.out.labels{s};
                mk = marks([marks.stratum] == s);
                if schema2
                    st.quantities = PsyRATSensitivityDisplayFixture.quantityTable(10,fr,ft,fo,mk);
                else
                    st.quantities = PsyRATSensitivityDisplayFixture.quantityTable(10,fr,ft,fo);
                end
                st.sampler = struct('c_divergent','passed','c_treedepth','passed', ...
                    'c_ebfmi','passed');
                frozen = strcmp(kind,'frozen') && s == 1;
                if schema2
                    st.sampler.c_frozen = 'passed';
                    st.sampler.lp_longest_repeat_run = [3 2 4 2];
                    st.sampler.lp_frozen_run_min = 10;
                    if frozen
                        st.sampler.c_frozen = 'failed';
                        st.sampler.lp_longest_repeat_run = [3 12 2 4];
                    end
                end
                st.reasons = {};
                st.reasons16 = {};
                spass = isempty(fr) && isempty(ft) && isempty(fo) && ~frozen;
                g = struct('passed',spass,'status',PsyRATSensitivityDisplayFixture.word(spass));
                st.analysis15 = g;
                st.analysis16 = g;
                G.strata = [G.strata st];
            end
            %the overall analyses of the record (what a fresh evaluation is read by)
            allpass = all(arrayfun(@(x) x.analysis15.passed,G.strata));
            for an = {'analysis15','analysis16'}
                G.(an{1}) = struct('applicable',true,'passed',allpass,'evaluable',true, ...
                    'status',PsyRATSensitivityDisplayFixture.word(allpass),'codes',{{}}, ...
                    'reasons',{{}},'mean_not_certified', ...
                    PsyRATSensitivityDisplayFixture.markRecord(marks,rel.out.labels,an{1}));
            end
            attempts = struct('attempt',1,'num_warmup',1000,'num_samples',2000, ...
                'gate_category','passed','decision','accept','decision_reason','gate_passed', ...
                'gate',G);
            switch kind
                case 'pass'
                case 'pass_marked'
                    Q = PsyRATSensitivityDisplayFixture.storedMarks(Q,G,is16);
                case 'fail_marked'
                    attempts.gate_category = 'failed_allowed';
                    attempts.decision = 'stop';
                    attempts.decision_reason = 'declined_by_user';
                    Q = PsyRATSensitivityDisplayFixture.failed(Q,is16,{'rhat_high'});
                    Q.final_decision = 'stop';
                    Q.final_decision_reason = 'declined_by_user';
                    Q = PsyRATSensitivityDisplayFixture.storedMarks(Q,G,is16);
                case 'unqualified_marked'
                    %the gate passed (every stratum); the early check did not
                    Q.qualified = false;
                    Q.early_check_passed = false;
                    Q.analysis15.qualified = false;
                    Q.analysis15.codes = {'early_check_failed'};
                    Q.analysis15.reasons = {'early_check_failed'};
                    if is16
                        Q.analysis16 = Q.analysis15;
                    end
                    attempts.decision = 'stop';
                    attempts.decision_reason = 'early_check_failed';
                    Q.final_decision = 'stop';
                    Q.final_decision_reason = 'early_check_failed';
                    Q = PsyRATSensitivityDisplayFixture.storedMarks(Q,G,is16);
                case 'frozen'
                    a1 = attempts;
                    a1.gate_category = 'failed_allowed';
                    a1.decision = 'refit';
                    a1.decision_reason = 'refit_allowed_reasons';
                    a2 = attempts;
                    a2.attempt = 2;
                    a2.num_warmup = 2000;
                    a2.num_samples = 4000;
                    a2.gate_category = 'failed_frozen';
                    a2.decision = 'stop';
                    a2.decision_reason = 'frozen_chain';
                    a2.gate.analysis15.codes = {'frozen_chain'};
                    a2.gate.analysis16.codes = {'frozen_chain'};
                    attempts = [a1 a2];
                    Q = PsyRATSensitivityDisplayFixture.failed(Q,is16,{'frozen_chain'});
                    Q.n_fits = 2; Q.n_refits = 1; Q.refitted = true;
                    Q.final_decision = 'stop';
                    Q.final_decision_reason = 'frozen_chain';
                case {'early_failed','final_category','finalize_error'}
                    %every stratum's gate passed; the run is not qualified
                    codemap = struct('early_failed','early_check_failed', ...
                        'final_category','final_fit_category_not_passed', ...
                        'finalize_error','finalize_error');
                    code = codemap.(kind);
                    Q.qualified = false;
                    Q.analysis15.qualified = false;
                    Q.analysis15.codes = {code};
                    Q.analysis15.reasons = {code};
                    if is16
                        Q.analysis16 = Q.analysis15;
                    end
                    if strcmp(kind,'early_failed')
                        Q.early_check_passed = false;
                        attempts.decision = 'stop';
                        attempts.decision_reason = 'early_check_failed';
                        Q.final_decision = 'stop';
                        Q.final_decision_reason = 'early_check_failed';
                    elseif strcmp(kind,'finalize_error')
                        Q.errors = {'finalize_error:history:test'};
                        Q.analysis15.reasons = {'finalize_error:history:test'};
                        if is16
                            Q.analysis16.reasons = Q.analysis15.reasons;
                        end
                    end
                case 'a15_not_passed'
                    %analysis 16 only: its gate passed, the analysis-15 gate
                    %of the same record did not (finalize marks it so)
                    Q.qualified = false;
                    Q.analysis15.qualified = false;
                    Q.analysis15.gate_passed = false;
                    Q.analysis15.gate_status = 'failed';
                    Q.analysis15.codes = {'rhat_high'};
                    Q.analysis16.qualified = false;
                    Q.analysis16.codes = {'analysis15_gate_not_passed'};
                    Q.analysis16.reasons = {'analysis15_gate_not_passed'};
                case {'fail2','fail_nodraws'}
                    attempts.gate_category = 'failed_allowed';
                    attempts.decision = 'stop';
                    attempts.decision_reason = 'declined_by_user';
                    Q = PsyRATSensitivityDisplayFixture.failed(Q,is16,{'rhat_high','ess_tail_low'});
                    Q.final_decision = 'stop';
                    Q.final_decision_reason = 'declined_by_user';
                case 'refit'
                    ladder = [1000 2000; 2000 4000; 4000 8000];
                    decisions = {'refit','refit','stop'};
                    whys = {'refit_allowed_reasons','refit_allowed_reasons','refit_limit_reached'};
                    a = attempts;
                    attempts = repmat(a,1,3);
                    for k = 1:3
                        attempts(k).attempt = k;
                        attempts(k).num_warmup = ladder(k,1);
                        attempts(k).num_samples = ladder(k,2);
                        attempts(k).gate_category = 'failed_allowed';
                        attempts(k).decision = decisions{k};
                        attempts(k).decision_reason = whys{k};
                    end
                    Q = PsyRATSensitivityDisplayFixture.failed(Q,is16,{'rhat_high','ess_tail_low'});
                    Q.n_fits = 3; Q.n_refits = 2; Q.refitted = true;
                    Q.final_decision = 'stop';
                    Q.final_decision_reason = 'refit_limit_reached';
                otherwise
                    error('PsyRATSensitivityDisplayFixture:kind','Unknown kind %s.',kind);
            end
            H = struct('schema',1,'attempts',attempts,'n_fits',numel(attempts), ...
                'n_refits',numel(attempts) - 1,'refitted',numel(attempts) > 1, ...
                'final_decision',Q.final_decision,'final_decision_reason',Q.final_decision_reason);
            rel.out.conv = struct('converged',1,'ndivergent',0);
            rel.out.conv.gamma_difftrt_gate = struct('schema',1, ...
                'stored_in','out.conv.gamma_difftrt_refit.attempts','attempt',numel(attempts), ...
                'found',true,'record',[]);
            rel.out.conv.gamma_difftrt_refit = H;
            rel.out.conv.gamma_difftrt_qualification = Q;
            rel = PsyRATSensitivityDisplayFixture.withCertificate(rel);
        end

        function M = markRecord(marks,labels,an)
            %analysisNN.mean_not_certified of the gate (its layout and
            %counts; psyrat_gamma_difftrt_gate, local_mark_counts): the
            %marked rows of analysis AN's set, a participant row in
            %analysis 16 only.
            tags = {'CE','CS','CES'};
            names = {marks.name};
            part = startsWith(names,'participant.');
            keep = ~part | strcmp(an,'analysis16');
            kinds = zeros(1,numel(names));
            for k = find(part)
                bits = strsplit(names{k},'.');
                kinds(k) = find(strcmp(tags,bits{2}));
            end
            cak = zeros(1,3);
            for c = 1:3
                cak(c) = nnz(keep & ~part) + nnz(keep & part & kinds == c);
            end
            idx = find(keep);
            M = struct('count',numel(idx), ...
                'quantities',{names(idx)},'khat',[marks(idx).khat], ...
                'reasons',{{marks(idx).kind}}, ...
                'n_khat_high',nnz(strcmp({marks(idx).kind},'khat_high')), ...
                'n_khat_unavailable',nnz(strcmp({marks(idx).kind},'khat_unavailable')), ...
                'count_at_kind',cak,'n_participant_rows',nnz(keep & part));
            %the gate prefixes the stratum in the names of the analysis
            %record (finalize copies them as they are)
            st = [marks(idx).stratum];
            for k = 1:numel(idx)
                M.quantities{k} = ['stratum ' labels{st(k)} ': ' M.quantities{k}];
            end
        end

        function Q = storedMarks(Q,G,is16)
            %The stored qualification's copy (psyrat_gamma_difftrt_finalize,
            %local_marks): count, count_at_kind and the names.
            ans_ = {'analysis15'};
            if is16
                ans_{end+1} = 'analysis16';
            end
            for an = ans_
                m = G.(an{1}).mean_not_certified;
                Q.(an{1}).mean_not_certified = struct('count',m.count, ...
                    'count_at_kind',m.count_at_kind,'quantities',{m.quantities});
            end
        end

        function rel = withCertificate(rel)
            %A certificate record that belongs to REL as it is now (class
            %help). Only the fields the stored-record check reads.
            nstrata = numel(rel.out.labels);
            fps = cell(1,nstrata);
            for s = 1:nstrata
                binding = struct('stratum',s);
                binding.order_source = rel.out.b{s};
                [~,~,~,fps{s}] = psyrat_gamma_difftrt_chainorder([],[],binding);
            end
            rel.out.gamma_difftrt_certificate = struct('schema',1, ...
                'kind','psyrat_gamma_difftrt_certificate_record', ...
                'fit',struct('status','complete','items',struct('draws_fingerprint',{fps})), ...
                'summary_at_fit',psyrat_gamma_difftrt_certificate('summary'), ...
                'gate_inputs',[],'errors',{cell(1,0)});
            %last: the digest of the gate's non-draw inputs as REL holds them
            rel.out.gamma_difftrt_certificate.gate_inputs = ...
                psyrat_gamma_difftrt_certificate('gate_inputs',rel);
        end

        function REL = finalizedResult(root,subject,variant)
            %Built once per MATLAB session, subject and VARIANT (unit 10c:
            %several slow tests share it; a gate evaluation and a finalize
            %each). VARIANT '' (default) is the healthy fixture; 'crossing'
            %(final review, Major 2) plants the one tail-k crossing of
            %TestGammaDifftrtGate's 'crossing15' fixture (the trial-by-
            %occasion SD of event 1, PsyRATGammaGateFixture.plantedSdTo), so
            %the gate passes with one marked mean, 'varcomp.s_io,1'.
            if nargin < 3
                variant = '';
            end
            persistent cache
            if isempty(cache)
                cache = containers.Map('KeyType','char','ValueType','any');
            end
            %Second review of 999267d, finding 14: the key also holds the
            %checkout and the digests of the fit-side files and of the
            %summary side INSTALLED NOW. The cached result's certificate
            %record names the code installed when it was built, and the
            %resolver compares it with the code installed at view time; so
            %an edit to a closure file in this MATLAB session must build the
            %fixture again instead of returning one whose record names the
            %code before the edit. When either digest is unavailable (for
            %example while a path double shadows a closure file) the result
            %is built and not cached, since no key can name its code.
            F = psyrat_gamma_difftrt_certificate('fit_files');
            S = psyrat_gamma_difftrt_certificate('summary');
            key = sprintf('%d|%s|%s|%s|%s',double(subject),variant,char(root), ...
                F.files_digest,S.digest);
            cacheable = ~isempty(F.files_digest) && ~isempty(S.digest);
            if cacheable && isKey(cache,key)
                REL = cache(key);
                return
            end
            REL = PsyRATSensitivityDisplayFixture.finalizedResultNew(root,subject,variant);
            if cacheable
                cache(key) = REL;
            end
        end

        function REL = finalizedResultNew(root,subject,variant)
            %The real route (class help, A REAL RECORD): the gate fixture,
            %what a shipped CmdStan fit stores besides, the real gate at the
            %default selection (grid 3), and the real finalize with the run
            %record postfit leaves for one shipped fit that passed.
            if nargin < 3
                variant = '';
            end
            args = {'Subject',subject};
            if strcmp(variant,'crossing')
                args = [args {'Override',{'sd_to',1, ...
                    PsyRATGammaGateFixture.plantedSdTo('crossing',1,1)}}];
            end
            REL = PsyRATGammaGateFixture.build(args{:});
            REL.seed = 12345;
            REL.priors = psyrat_default_priors();
            REL.engine = 'cmdstan';
            REL.nchains = 4;
            REL.psyratver = 'test';
            REL.filename = 'finalize_fixture.psyrat';
            REL.out.conv.converged = 1;
            [~,REL.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(REL);
            golden = fullfile(root,'tests','golden','stan','dynrel_gamma_ls_diff_trt_onefacet.stan');
            lines = regexp(fileread(golden),'(\r\n|\n|\r)','split')';
            if ~isempty(lines) && isempty(lines{end})
                lines(end) = [];
            end
            programhash = psyrat_hash_struct(lines);
            for s = 1:numel(REL.out.labels)
                a = REL.out.sampler_diag{s}.args;
                a.adapt_delta = 0.95;
                a.max_treedepth = 12;
                a.init = 0.1;
                a.nchains = 4;
                a.num_warmup = 1000;
                a.num_samples = 2000;
                a.seed = 12345;
                a.threads_per_chain_requested = 1;
                a.num_threads = [];
                REL.out.sampler_diag{s}.args = a;
                REL.out.sampler_diag{s}.args_echo.stan_version = repmat({'2.38.0'},1,4);
                REL.out.sampler_diag{s}.args_echo.stanc_version = repmat({'stanc3 v2.38.0'},1,4);
                REL.out.sampler_diag{s}.args_echo.stancflags = repmat({'<empty>'},1,4);
                REL.out.sampler_diag{s}.cmdstan_build = struct('make_local_sha256','absent', ...
                    'stanc_sha256',repmat('e',1,64),'make_settings_sha256',repmat('c',1,64), ...
                    'reasons',{cell(1,0)});
                m = REL.out.conv.data{s}{1,8};
                m.model_source_hash = programhash;
                m.model_data_hash = psyrat_hash_struct(struct('stratum',s));
                REL.out.conv.data{s}{1,8} = m;
            end
            G = psyrat_gamma_difftrt_gate(REL,struct('ngrid',3));
            P = psyrat_gamma_difftrt_policy();
            n = 15 + strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
            args = cellfun(@(d) d.args,REL.out.sampler_diag,'UniformOutput',false);
            att = struct('attempt',1,'num_warmup',1000,'num_samples',2000,'seed',12345, ...
                'sampler_args',{args},'nstrata',numel(REL.out.labels),'gate',G, ...
                'gate_category','passed','decision','accept','decision_reason','gate_passed', ...
                'wall_cap_value','');
            gstate = struct('schema',1,'analysis',n,'analysis_name',REL.analysis, ...
                'policy_version',P.version,'final_gate',G,'attempts',att,'gate_calls',1, ...
                'interactive',false,'setting_source','shipped', ...
                'dev_inputs',struct('fixed_centers',false,'wall_cap_set',false));
            gstate.fit_files_at_start = psyrat_gamma_difftrt_certificate('fit_files');
            evalc('REL = psyrat_gamma_difftrt_finalize(REL,gstate);');
        end

        function rel = staleRecord(rel,how)
            %Make the stored record of a withQualification result stale.
            switch how
                case 'draws'          %other b draws than the certificate's
                    rel.out.b{1}{1,1} = rel.out.b{1}{1,1} + 1e-9;
                case 'summary'        %other summary code at fit time
                    rel.out.gamma_difftrt_certificate.summary_at_fit.digest = repmat('0',1,64);
                case 'inputs'         %another non-draw input of the gate
                    rel.out.ntrials_ev = rel.out.ntrials_ev + 1;
                case 'no_certificate'
                    rel.out = rmfield(rel.out,'gamma_difftrt_certificate');
                case 'selection'      %a verdict stored at another interval width
                    rel.out.conv.gamma_difftrt_qualification.selection.CI = 0.9;
                case 'one_kind'       %a verdict stored for one participant kind only
                    rel.out.conv.gamma_difftrt_qualification.selection.reltype = 3;
                case 'malformed_selection'  %a stored selection field that is not readable
                    rel.out.conv.gamma_difftrt_qualification.selection.CI = 'x';
                case 'repeated_kinds' %a coefficient kind listed twice
                    rel.out.conv.gamma_difftrt_qualification.selection.reltype = [1 2 3 3];
                otherwise
                    error('PsyRATSensitivityDisplayFixture:how','Unknown %s.',how);
            end
        end

        function Q = failed(Q,is16,codes)
            Q.qualified = false;
            Q.analysis15.qualified = false;
            Q.analysis15.gate_passed = false;
            Q.analysis15.gate_status = 'failed';
            Q.analysis15.codes = codes;
            Q.analysis15.reasons = codes;
            if is16
                Q.analysis16 = Q.analysis15;
            end
        end

        function w = word(passed)
            if passed
                w = 'passed';
            else
                w = 'failed';
            end
        end

        function T = quantityTable(n,failRhat,failTail,failOwn,marks)
            %A per-quantity table in the gate's layout (gate header, OUTPUT,
            %"quantities"): n gated quantities of both sets, every criterion
            %passed except R-hat for rows failRhat and tail ESS for failTail;
            %rows failOwn failed with no draws (every criterion column
            %'unavailable', reason draws_unavailable).
            %Two more rows are present and must not be counted: one not
            %gated, one excluded as a structural constant, each failing R-hat.
            if nargin < 4
                failOwn = [];
            end
            %MARKS (schema 2; struct array name, kind, khat): passing rows 5,
            %6, ... are renamed and put in the state 'mean_not_certified',
            %with c_khat 'failed' (khat_high) or 'unavailable'
            %(khat_unavailable), reason '' and the column not_certified; the
            %columns not_certified and khat exist whenever MARKS is given.
            schema2 = nargin >= 5;
            crit = {'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_abs','c_mcse_rel_mean', ...
                'c_mcse_rel_sd','c_ess_lower','c_ess_upper','c_khat'};
            K = n + 2;
            T = table();
            T.name = arrayfun(@(k) sprintf('varcomp.q%d',k),(1:K)','UniformOutput',false);
            T.gated = [true(n,1); false; true];
            T.in15 = true(K,1);
            T.in16 = true(K,1);
            T.outcome = repmat({'passed'},K,1);
            T.reason = repmat({''},K,1);
            for k = 1:numel(crit)
                T.(crit{k}) = repmat({'passed'},K,1);
            end
            T.c_rhat(n+1:n+2) = {'failed'};
            T.outcome(n+1) = {'not_gated'};
            T.outcome(n+2) = {'excluded'};
            for k = reshape(failRhat,1,[])
                T.c_rhat{k} = 'failed';
                T.outcome{k} = 'failed';
                T.reason{k} = 'rhat_high';
            end
            for k = reshape(failTail,1,[])
                T.c_ess_tail{k} = 'failed';
                T.outcome{k} = 'failed';
                T.reason{k} = 'ess_tail_low';
            end
            for k = reshape(failOwn,1,[])
                for c = 1:numel(crit)
                    T.(crit{c}){k} = 'unavailable';
                end
                T.outcome{k} = 'failed';
                T.reason{k} = 'draws_unavailable';
            end
            if schema2
                T.khat = 0.1 + (1:K)'/100;
                for m = 1:numel(marks)
                    k = 4 + m;
                    T.name{k} = marks(m).name;
                    T.outcome{k} = 'mean_not_certified';
                    T.reason{k} = '';
                    T.khat(k) = marks(m).khat;
                    if strcmp(marks(m).kind,'khat_unavailable')
                        T.c_khat{k} = 'unavailable';
                    else
                        T.c_khat{k} = 'failed';
                    end
                end
                nc = repmat({''},K,1);
                for m = 1:numel(marks)
                    nc{4 + m} = marks(m).kind;
                end
                T.not_certified = nc;   %the LAST column, as in the gate
                %a participant row belongs to analysis 16 only (the gate's
                %sets; unit 10c round 2, ruling 5)
                T.in15 = ~startsWith(T.name,'participant.');
            end
        end

        % ----------------------------------------------- counting doubles

        function env = install()
            env = struct('folders',{{}});
            names = {'psyrat_gamma_difftrt_sensitivity_table','psyrat_gamma_difftrt_sensitivity', ...
                'psyrat_gamma_difftrt_gate','psyrat_gamma_difftrt_sensitivity_rows', ...
                'psyrat_gamma_difftrt_gate_lines'};
            for k = 1:numel(names)
                d = tempname;
                mkdir(d);
                env.folders{end+1} = d;
                PsyRATSensitivityDisplayFixture.writeDouble(d,names{k});
            end
            PsyRATSensitivityDisplayFixture.resetLog('forward',{});
            for k = 1:numel(env.folders)
                addpath(env.folders{k},'-begin');
            end
            rehash;
            for k = 1:numel(names)
                if ~startsWith(which(names{k}),env.folders{k})
                    PsyRATSensitivityDisplayFixture.uninstall(env);
                    error('PsyRATSensitivityDisplayFixture:double', ...
                        'The %s double is not the resolved function (%s).',names{k},which(names{k}));
                end
            end
        end

        function d = installLabelTable(rel,label)
            %A path double of psyrat_gamma_difftrt_label_table (a data file
            %OUTSIDE both certificates, so shadowing it changes no digest)
            %that returns the shipped table with LABEL for both analyses and
            %the validated digests of REL's certificate record: the TEST
            %label table of the certificate tests (localTestTable), for
            %routes that take no label_table option (the viewer, the
            %report). Remove it with uninstallFolder.
            C = rel.out.gamma_difftrt_certificate;
            d = tempname;
            mkdir(d);
            body = { ...
                'function T = psyrat_gamma_difftrt_label_table()'
                '%TEST DOUBLE (unit 10c): the shipped table with a test label and digests.'
                '%It counts its calls (second review of 999267d, finding 13): only the'
                '%resolver reads the label table, so the count is the number of label'
                '%resolutions, the only route by which a display reaches the gate.'
                'n = getappdata(0,''PsyRATU10cLabelTableCalls''); if isempty(n), n = 0; end'
                'setappdata(0,''PsyRATU10cLabelTableCalls'',n + 1);'
                '%An action set with setLabelTableAction runs once, first (code review of'
                '%the solfix2 diff, note (a)): a stand-in for a callback that runs while the'
                '%resolver is reading, so at the start of an evaluation on request.'
                'act = getappdata(0,''PsyRATU10cLabelTableAction'');'
                'if ~isempty(act), rmappdata(0,''PsyRATU10cLabelTableAction''); act(); end'
                'f = fileparts(mfilename(''fullpath''));'
                'rmpath(f);'
                'back = onCleanup(@() addpath(f,''-begin'')); %#ok<NASGU>'
                'T = psyrat_gamma_difftrt_label_table();'
                '%Pre-freeze review, C2: a complete entry (a record and every required'
                '%region bound, wide enough that the fixture lies inside).'
                'T.record = ''TEST RECORD (PsyRATSensitivityDisplayFixture)'';'
                'for an = {''analysis15'',''analysis16''}'
                sprintf('    T.(an{1}).label = ''%s'';',label)
                '    T.(an{1}).text = [''TEST LINE '' an{1}];'
                '    T.(an{1}).region = PsyRATSensitivityDisplayFixture.wideRegion();'
                sprintf('    T.(an{1}).validated_fit_digest = ''%s'';',C.fit.digest)
                sprintf('    T.(an{1}).validated_summary_digest = ''%s'';',C.summary_at_fit.digest)
                'end'
                'end'};
            fid = fopen(fullfile(d,'psyrat_gamma_difftrt_label_table.m'),'w');
            fprintf(fid,'%s\n',body{:});
            fclose(fid);
            addpath(d,'-begin');
            rehash;
        end

        function r = wideRegion()
            %Pre-freeze review, C2: every required region bound of the label
            %table set (psyrat_gamma_difftrt_label_table, REQUIRED BOUNDS),
            %wide enough to hold any fixture design; strata, optional, [].
            r = struct('participants',[0 1e9],'occasions',[0 1e9],'moderators',[0 1e9], ...
                'trials_per_cell',[0 1e9],'missing_cell_share',[0 0],'scores',[0 1e12], ...
                'strata',[]);
        end

        function d = installQuestdlg(answer)
            %A questdlg double that answers ANSWER (the G110 double answers
            %'' = a closed dialog), first on the path.
            %Second review of 999267d, findings 5 and 13: it also counts its
            %calls (calls(), resetCalls()), so that a test can tell that the
            %eligible path asked the question, and before answering it runs
            %the action set with setQuestdlgAction, if any: a deterministic
            %stand-in for a callback that MATLAB runs while the real dialog
            %waits (uiwait), such as a Show press queued before the dialog.
            d = tempname;
            mkdir(d);
            fid = fopen(fullfile(d,'questdlg.m'),'w');
            fprintf(fid,'function a = questdlg(varargin)\n');
            fprintf(fid,'%%TEST DOUBLE (unit 10c): answers a fixed button.\n');
            fprintf(fid,'n = getappdata(0,''PsyRATU10cQuestdlgCalls''); if isempty(n), n = 0; end\n');
            fprintf(fid,'setappdata(0,''PsyRATU10cQuestdlgCalls'',n + 1);\n');
            fprintf(fid,'act = getappdata(0,''PsyRATU10cQuestdlgAction'');\n');
            fprintf(fid,'if ~isempty(act), act(); end\n');
            fprintf(fid,'a = ''%s'';\n',answer);
            fprintf(fid,'end\n');
            fclose(fid);
            addpath(d,'-begin');
            rehash;
        end

        function uninstallFolder(d,names)
            if contains([pathsep path pathsep],[pathsep d pathsep])
                rmpath(d);
            end
            if isfolder(d)
                rmdir(d,'s');
            end
            if nargin >= 2
                clear(names{:});
            end
            rehash;
        end

        function C = calls()
            %(second review of 999267d, finding 13) the calls the label-table
            %and questdlg doubles counted since resetCalls (0 when none).
            C = struct('label_table',0,'questdlg',0);
            n = getappdata(0,'PsyRATU10cLabelTableCalls');
            if ~isempty(n); C.label_table = n; end
            n = getappdata(0,'PsyRATU10cQuestdlgCalls');
            if ~isempty(n); C.questdlg = n; end
        end

        function resetCalls()
            %Forget the counts and the questdlg action (findings 5 and 13).
            for k = {'PsyRATU10cLabelTableCalls','PsyRATU10cQuestdlgCalls', ...
                    'PsyRATU10cQuestdlgAction','PsyRATU10cLabelTableAction'}
                if isappdata(0,k{1})
                    rmappdata(0,k{1});
                end
            end
        end

        function setQuestdlgAction(fn)
            %(finding 5) FN, a function handle with no input, runs inside the
            %next questdlg double calls before the answer; [] removes it.
            setappdata(0,'PsyRATU10cQuestdlgAction',fn);
        end

        function setLabelTableAction(fn)
            %(code review of the solfix2 diff, note (a)) FN, a function handle
            %with no input, runs ONCE, at the next call of the label-table
            %double (installLabelTable), before the table is read; it is
            %removed before it runs, so a resolver call inside FN does not
            %run it again. [] removes it.
            if isempty(fn)
                if isappdata(0,'PsyRATU10cLabelTableAction')
                    rmappdata(0,'PsyRATU10cLabelTableAction');
                end
            else
                setappdata(0,'PsyRATU10cLabelTableAction',fn);
            end
        end

        function L = evaluatedLabel(rel,status,G,sel)
            %A resolver output L of an evaluation on request, in the
            %documented layout (psyrat_gamma_difftrt_qualification, OUTPUT),
            %with the given gate record and the own analysis's STATUS
            %('validated_label' with label 'supported', or 'unqualified').
            own = 'analysis15';
            other = 'analysis16';
            if strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt')
                own = 'analysis16';
                other = 'analysis15';
            end
            A = struct('applicable',true,'table_label','supported','label','supported', ...
                'status',status,'text','TEST LINE','reasons',{{}},'numerically_qualified',true, ...
                'qualification_source','gate_evaluated','stored_default_verdict',[], ...
                'refitted',[],'outside_region',false,'region_unchecked',false, ...
                'region_notice',struct('evaluated',false,'outside',[],'unchecked',false, ...
                'reason','','entries',struct('stratum',{},'quantity',{},'value',{},'bounds',{})));
            if ~strcmp(status,'validated_label')
                %as the resolver words it (local_gate_verdict): the gate's
                %codes and the early check's, after this reason
                A.label = 'development_only';
                A.text = '';
                A.numerically_qualified = false;
                A.reasons = {'gate_not_passed_for_selection'};
                if isstruct(G) && isscalar(G) && isfield(G,own)
                    A.reasons = [A.reasons reshape(cellstr(G.(own).codes),1,[])];
                end
            end
            %the resolver's copy of the marks of the record evaluated (unit 10c
            %round 2: psyrat_gamma_difftrt_qualification, mean_not_certified)
            A.mean_not_certified = [];
            m = [];
            if isstruct(G) && isscalar(G) && isfield(G,own) && isfield(G.(own),'mean_not_certified')
                m = G.(own).mean_not_certified;
            end
            if isstruct(m) && isfield(m,'count_at_kind')
                %the resolver's form (local_marks_of, unit 10c round 4): a
                %1-by-3 cell, [] for a kind the gate did not evaluate
                ck = cell(1,3);
                for j = 1:3
                    if isfinite(m.count_at_kind(j))
                        ck{j} = m.count_at_kind(j);
                    end
                end
                A.mean_not_certified = struct('count',m.count,'count_at_kind',{ck}, ...
                    'n_participant_rows',m.n_participant_rows);
            end
            L = struct('schema',1,'analysis',rel.analysis,'applicable',true,'selection',sel, ...
                'gate_calls',1,'gate_record',G);
            L.(own) = A;
            B = A;
            B.applicable = false;
            B.status = 'not_applicable';
            B.label = '';
            L.(other) = B;
        end

        function d = installThrowing()
            %Doubles of the two new display functions that THROW, first on
            %the path, in one new folder (removed by uninstallThrowing). Used
            %to show that the report's existing files do not depend on them
            %and that a display defect cannot fail psyrat_report.
            d = tempname;
            mkdir(d);
            for name = {'psyrat_gamma_difftrt_sensitivity_rows','psyrat_gamma_difftrt_gate_lines'}
                fid = fopen(fullfile(d,[name{1} '.m']),'w');
                fprintf(fid,'function varargout = %s(varargin)\n',name{1});
                fprintf(fid,'%%TEST DOUBLE (unit 10b): always throws.\n');
                fprintf(fid,'error(''PsyRATU10b:thrown'',''%s double throws'');\n',name{1});
                fprintf(fid,'end\n');
                fclose(fid);
            end
            addpath(d,'-begin');
            rehash;
            assert(startsWith(which('psyrat_gamma_difftrt_sensitivity_rows'),d));
            assert(startsWith(which('psyrat_gamma_difftrt_gate_lines'),d));
        end

        function uninstallThrowing(d)
            if contains([pathsep path pathsep],[pathsep d pathsep])
                rmpath(d);
            end
            if isfolder(d)
                rmdir(d,'s');
            end
            clear('psyrat_gamma_difftrt_sensitivity_rows','psyrat_gamma_difftrt_gate_lines');
            rehash;
        end

        function uninstall(env)
            for k = 1:numel(env.folders)
                d = env.folders{k};
                if contains([pathsep path pathsep],[pathsep d pathsep])
                    rmpath(d);
                end
                if isfolder(d)
                    rmdir(d,'s');
                end
            end
            if isappdata(0,PsyRATSensitivityDisplayFixture.LogKey)
                rmappdata(0,PsyRATSensitivityDisplayFixture.LogKey);
            end
            clear('psyrat_gamma_difftrt_sensitivity_table','psyrat_gamma_difftrt_sensitivity', ...
                'psyrat_gamma_difftrt_gate','psyrat_gamma_difftrt_sensitivity_rows', ...
                'psyrat_gamma_difftrt_gate_lines');
            rehash;
        end

        function resetLog(mode,script)
            %MODE 'forward' or 'script'; SCRIPT a cell of tables, one per
            %stratum, returned in 'script' mode.
            L = struct('mode',mode,'script',{script},'table_calls',{cell(0,3)}, ...
                'tables',{{}},'record_calls',0,'gate_calls',0,'rows_calls',0, ...
                'gate_lines_calls',0);
            setappdata(0,PsyRATSensitivityDisplayFixture.LogKey,L);
        end

        function L = log()
            L = getappdata(0,PsyRATSensitivityDisplayFixture.LogKey);
        end

        function writeDouble(d,name)
            key = PsyRATSensitivityDisplayFixture.LogKey;
            restore = {'f = fileparts(mfilename(''fullpath''));', ...
                'rmpath(f);', ...
                'back = onCleanup(@() addpath(f,''-begin'')); %#ok<NASGU>'};
            switch name
                case 'psyrat_gamma_difftrt_sensitivity_table'
                    body = [{ ...
                        sprintf('function T = %s(varargin)',name), ...
                        '%TEST DOUBLE (unit 10b): logs the call; scripted or forwarded.', ...
                        sprintf('L = getappdata(0,''%s'');',key), ...
                        'sel = [];', ...
                        'if numel(varargin) >= 3; sel = varargin{3}; end', ...
                        'an = '''';', ...
                        'if isstruct(varargin{1}) && isfield(varargin{1},''analysis''); an = varargin{1}.analysis; end', ...
                        'L.table_calls(end+1,:) = {an, varargin{2}, sel};', ...
                        sprintf('setappdata(0,''%s'',L);',key), ...
                        'if strcmp(L.mode,''script'')', ...
                        '    T = L.script{varargin{2}};', ...
                        'else'}, ...
                        cellfun(@(x) ['    ' x],restore,'UniformOutput',false), ...
                        {sprintf('    T = %s(varargin{:});',name), ...
                        'end', ...
                        '%read the log again: doubles called during the forwarded call updated it', ...
                        sprintf('L = getappdata(0,''%s'');',key), ...
                        'L.tables{end+1} = T;', ...
                        sprintf('setappdata(0,''%s'',L);',key), ...
                        'end'}];
                case 'psyrat_gamma_difftrt_sensitivity'
                    body = [{ ...
                        sprintf('function varargout = %s(varargin)',name), ...
                        '%TEST DOUBLE (unit 10b): counts record computations (not service calls) and forwards.', ...
                        sprintf('L = getappdata(0,''%s'');',key), ...
                        'if isempty(varargin) || ~ischar(varargin{1})', ...
                        '    L.record_calls = L.record_calls + 1;', ...
                        sprintf('    setappdata(0,''%s'',L);',key), ...
                        'end'}, restore, ...
                        {sprintf('[varargout{1:nargout}] = %s(varargin{:});',name), ...
                        'end'}];
                otherwise
                    field = struct('psyrat_gamma_difftrt_gate','gate_calls', ...
                        'psyrat_gamma_difftrt_sensitivity_rows','rows_calls', ...
                        'psyrat_gamma_difftrt_gate_lines','gate_lines_calls');
                    body = [{ ...
                        sprintf('function varargout = %s(varargin)',name), ...
                        '%TEST DOUBLE (unit 10b): counts calls and forwards.', ...
                        sprintf('L = getappdata(0,''%s'');',key), ...
                        sprintf('L.%s = L.%s + 1;',field.(name),field.(name)), ...
                        sprintf('setappdata(0,''%s'',L);',key)}, restore, ...
                        {sprintf('[varargout{1:nargout}] = %s(varargin{:});',name), ...
                        'end'}];
            end
            fid = fopen(fullfile(d,[name '.m']),'w');
            fprintf(fid,'%s\n',body{:});
            fclose(fid);
        end

        % ------------------------------------------------------- readers

        function [head,records] = readBack(file)
            %HEAD: the text lines above the column-name record (first field
            %of each record, empty ones dropped). RECORDS: the data records,
            %each a 1-by-16 cell; in a CSV every field is text, in an XLSX
            %numbers are doubles.
            [~,~,ext] = fileparts(file);
            if strcmpi(ext,'.xlsx')
                C = readcell(file);
                recs = cell(size(C,1),1);
                for r = 1:size(C,1)
                    row = C(r,:);
                    for k = 1:numel(row)
                        if isa(row{k},'missing')
                            row{k} = '';
                        end
                    end
                    recs{r} = row;
                end
            else
                recs = G107ExportFixtures.parseCsv(fileread(file));
            end
            start = 0;
            for r = 1:numel(recs)
                f = recs{r};
                if numel(f) >= 2 && ischar(f{1}) && ischar(f{2}) && ...
                        strcmp(f{1},'Stratum') && strcmp(f{2},'PriorRow')
                    start = r;
                    break
                end
            end
            head = {};
            records = {};
            if start == 0
                return
            end
            for r = 1:start - 1
                f = recs{r};
                if ~isempty(f) && ischar(f{1}) && ~isempty(f{1})
                    head{end+1,1} = strjoin(cellfun(@PsyRATSensitivityDisplayFixture.asText, ...
                        f(~cellfun(@(x) isempty(x),f)),'UniformOutput',false),','); %#ok<AGROW>
                end
            end
            records = recs(start+1:end);
            keep = cellfun(@(f) numel(f) >= 1 && ~(numel(f) == 1 && isempty(f{1})),records);
            records = records(keep);
        end

        function t = asText(x)
            if ischar(x)
                t = x;
            elseif isnumeric(x) || islogical(x)
                t = sprintf('%.15g',x);
            else
                t = char(string(x));
            end
        end
    end
end
