function RELout = psyrat_gamma_difftrt_finalize(RELout,gstate)
%PSYRAT_GAMMA_DIFFTRT_FINALIZE Store the gate, refit history and qualification of a Gamma 15/16 fit.
%   RELOUT = PSYRAT_GAMMA_DIFFTRT_FINALIZE(RELOUT,GSTATE) is called by
%   psyrat_computevarcompwarp once, after the fit loop and immediately
%   before the result is saved. GSTATE is the run record that
%   psyrat_gamma_difftrt_prefit created and psyrat_gamma_difftrt_postfit
%   extended fit by fit.
%
%   FOR EVERY OTHER DESIGN (GSTATE empty) RELOUT is returned exactly as
%   received and nothing is printed.
%
%   FOR GAMMA ANALYSES 15/16 three fields are added under RELOUT.out.conv and
%   two under RELOUT.out (see CERTIFICATE AND SENSITIVITY RECORD below), and
%   nothing else in RELOUT changes:
%
%   out.conv.gamma_difftrt_refit
%       The refit history (specification section 3.3, "The result says that
%       it was refitted"): schema, policy_version, max_doublings,
%       iteration_ladder, analysis (15 or 16), interactive, setting_source,
%       explicit_rule, counts_before, requested, chains_shipped, dev_inputs,
%       attempts (one element per fit; fields listed in the header of
%       psyrat_gamma_difftrt_postfit), n_fits, n_refits, refitted,
%       final_decision, final_decision_reason, gate_calls,
%       final_gate_seconds.
%       THE GATE RECORD OF EVERY FIT, per-quantity tables included, is
%       attempts(k).gate, exactly as psyrat_gamma_difftrt_gate returned it
%       inside postfit ("for each analysis and fit, the gate record holds
%       the outcome of every criterion for every quantity", specification
%       3.2, "What is retained"). Nothing is recomputed here: the gate costs
%       a minute or more for a large analysis-16 result, and a second
%       evaluation would be a second, possibly different, record of the same
%       draws.
%
%   out.conv.gamma_difftrt_gate
%       A REFERENCE to the gate record of the final fit, not a copy:
%         schema      1
%         stored_in   'out.conv.gamma_difftrt_refit.attempts'
%         attempt     the number of the final fit, so the record is
%                     out.conv.gamma_difftrt_refit.attempts(attempt).gate
%         found       true when that element holds the record
%         record      [] normally. Only when the history does not hold the
%                     final record (a damaged run record), the record postfit
%                     kept is stored here, so that it is never lost.
%       WHY A REFERENCE. MAT-files do not share data between two variables or
%       fields, so storing the final record both here and in the history
%       would write the largest object of the result twice. Nothing reads
%       this field yet; the view-time label of a later unit can follow the
%       reference.
%
%   out.conv.gamma_difftrt_qualification
%       The compact verdict, at the DEFAULT selection only (the selection
%       the gate was evaluated at; a viewer that shows another selection
%       evaluates the gate again there, specification 3.2 and 3.4):
%         schema, policy_version, analysis, driving_analysis, selection
%         qualified            the value of the driving analysis below
%         analysis15, analysis16
%                              per analysis: applicable, gate_passed,
%                              gate_status, gate_evaluable, qualified,
%                              codes, reasons, and mean_not_certified
%                              (count, count_at_kind and quantities: the
%                              gated rows whose mean the gate did not
%                              certify, copied from the gate record; see
%                              QUALIFIED WITH MEANS NOT CERTIFIED below)
%         early_check_passed   psyrat_checkconv's verdict on the final fit
%         n_fits, n_refits, refitted, final_decision, final_decision_reason
%         setting_source       'shipped' (the counts were substituted) or
%                              'user' (chosen by the user or a replayed
%                              sidecar); descriptive only
%         sampler_matches_shipped, sampler_mismatches
%                              see SHIPPED SETTING below
%         dev_inputs           fixed_centers, fixed_centers_value,
%                              wall_cap_set, wall_cap_values
%         priors_default       true when the fitted priors equal
%                              psyrat_default_priors (the development-only
%                              fixed centers set aside), false when they do
%                              not, [] when the result holds no priors
%         label_preconditions_met, label_precluded_by
%                              see LABEL below
%         errors               internal errors met while building the record
%
%   WHAT "QUALIFIED" MEANS HERE: NUMERICAL QUALIFICATION BY THE GATE, and
%   nothing else. Specification 3.3 says a fit that fails the gate is "saved
%   and marked unqualified"; it is the gate's verdict. For an applicable
%   analysis, qualified is true only when
%     (a) its gate PASSED AND WAS EVALUABLE at the default selection (a
%         record that says passed but not evaluable is not a pass: "Nothing
%         unavailable counts as a pass", 3.2); for analysis 16 also the
%         analysis-15 gate of the same record, which the 16 set contains,
%         passed and was evaluable (otherwise the record is inconsistent);
%     (b) the early check of the final fit passed;
%     (c) for the driving analysis only, postfit categorized the final fit
%         as 'passed' (a consistency check of the run record; on every path
%         of postfit's decision table (a) and (b) imply it, so it can only
%         catch a record in which they disagree, such as a postfit error
%         after a passing gate: 'final_fit_category_not_passed:<category>').
%   QUALIFIED WITH MEANS NOT CERTIFIED (owner ruling 1 of 2026-11-20). A
%   gated quantity whose estimated right-tail k is at or above the policy's
%   maximum, or whose k cannot be estimated, does not fail the gate: its
%   mean is marked "not certified", and no other number is affected.
%   A result can therefore be qualified while some of its quantities carry
%   that mark. So that this is never silent, each analysis of the record
%   holds mean_not_certified.count and mean_not_certified.quantities (the
%   names as the gate record lists them, each preceded by its stratum), and
%   the console line states the count. WHAT THE COUNT COUNTS: table rows at
%   the default selection. A participant quantity of analysis 16 is one row
%   per coefficient kind, so one marked at all three kinds adds three.
%   mean_not_certified.count_at_kind (1 by 3: CE, CS, CES) is the number a
%   display of one kind holds, with a participant quantity counted once;
%   the console line of an analysis-16 run prints both. The count is NaN
%   when the gate record holds no such field (a record that is not this
%   gate's), which means "unknown", never "none", and the console line then
%   says that the number is unknown. Which quantities are marked depends on
%   the selection; this record is for the default selection only.
%   Nothing about HOW the run was set up enters it. Development-only inputs
%   (fixed intercept prior centers, the wall-clock cap), user-supplied
%   priors and user-supplied sampler settings (overrides, chain count,
%   threading, counts off the ladder) do not make a result unqualified;
%   specification 3.4 lists them together as reasons a result cannot show
%   the table's label, and they are recorded in label_precluded_by (LABEL).
%   This matters for the calibration stage, every fit of which uses fixed
%   centers and must still be gate-qualified.
%   Gate reasons are the gate's own reason strings; the others are
%   'early_check_failed', 'gate_not_evaluable', 'analysis15_gate_not_passed'
%   (an analysis-16 record whose 15 gate did not pass), 'not_applicable'
%   (analysis 16 of an analysis-15 result), 'gate_record_missing' and
%   'finalize_error:<identifier>'.
%
%   SHIPPED SETTING. setting_source says who chose the counts; it is NOT the
%   test of whether the shipped setting was used, because a replay of a
%   shipped run through its run-configuration sidecar passes the counts
%   explicitly (psyrat_run's cfgfilled) and must still count as shipped.
%   sampler_matches_shipped compares VALUES with the policy
%   (psyrat_gamma_difftrt_policy, fields sampler and refit):
%     - fit k of the run asked for row k of refit.iteration_ladder (1,000 +
%       2,000, then 2,000 + 4,000, then 4,000 + 8,000), with the counts the
%       engine stamped on each fit (REL.nwarmup, REL.nsampling);
%     - for every fit and stratum, the sampler arguments the capture
%       recorded (REL.out.sampler_diag{s}.args, read after the fit from the
%       arguments MatlabStan passed) equal the shipped values: adapt_delta
%       0.95, max_treedepth 12, init 0.1, nchains 4, the ladder's counts,
%       threads_per_chain_requested 1 and num_threads absent or 1 (no
%       within-chain threading, section 3.3, "Threads");
%     - every FITTED stratum of every fit has captured arguments: the number
%       of strata the capture recorded is compared with the number fitted
%       (attempts(k).nstrata), and a stratum absent from the capture is
%       'sampler_args_unavailable:fitK:stratumS';
%     - the capture's comparison with CmdStan's own argument echo in the
%       final fit was made for every chain (args_echo.checked all true;
%       otherwise 'sampler_args_echo_unchecked:stratumS') and found no
%       disagreement (args_echo.mismatches empty; otherwise
%       'sampler_args_echo_mismatch:stratumS');
%     - every fit used the same seed (3.3, "Seeds"), judged from the
%       EVIDENCE: the seed the capture recorded for every fit and stratum
%       (sampler_args{s}.seed) must be one value, and a fit or stratum
%       without a recorded seed is a mismatch ('seed_unavailable:...'). The
%       seeds the engine stamped on the results (REL.seed) must agree too.
%   An argument that was not recorded is a mismatch ('..._unavailable'):
%   nothing unavailable counts as shipped.
%   REPLAYS. For 15/16 the wrapper writes the counts the run STARTED from
%   into the run-configuration sidecar, so a replay of a shipped run, refitted
%   or not, starts at row 1 of the ladder, refits as this policy allows with
%   the same seed, and matches the shipped setting by value (its
%   setting_source is 'user', because the replay passes the counts). A
%   replay is headless. When the user of an interactive original declined a
%   refit, the sidecar records the fit after which the run was stopped
%   (psyrat_write_runconfig, from final_decision_reason and n_fits of the
%   history stored here), and the replay stops after the same fit with the
%   decision reason 'stopped_as_recorded' (psyrat_gamma_difftrt_postfit), so
%   that it ends at the same final fit.
%
%   LABEL. The label a result may show is resolved at view time by a later
%   unit (specification 3.4); it also needs the certificates and the gate at
%   the displayed selection. This record supplies the run-time inputs of
%   that decision. label_precluded_by lists what rules a validated label out
%   whatever else holds (3.4: "no development-only input, user-supplied
%   prior, or user-supplied sampler setting was used"):
%     'development_only_input:fixed_centers', 'development_only_input:wall_cap',
%     'sampler_setting_not_shipped', 'user_supplied_priors',
%     'priors_unrecorded'.
%   label_preconditions_met is true when the list is empty.
%
%   CERTIFICATE AND SENSITIVITY RECORD (unit 9; specification 3.4 and
%   section 6, P5). After the three records above are stored:
%     out.gamma_difftrt_certificate
%         psyrat_gamma_difftrt_certificate('record',RELOUT): the fit
%         certificate (whole-file hashes of the fit side of the closure, the
%         CmdStan version, the emitted-program hashes, and the shipped
%         setting, refit history, priors and development-only inputs as
%         recorded above) and the summary certificate of the code installed
%         at fit time (summary_at_fit), and the digest of the gate's non-draw
%         inputs as this result holds them (gate_inputs: the inputs of the
%         verdict stored above; the resolver reuses that verdict only while
%         the digest is unchanged). The LABEL IS NOT STORED: it is
%         resolved at view time by psyrat_gamma_difftrt_qualification.
%     out.gamma_difftrt_sensitivity
%         1-by-S cell, the record of psyrat_gamma_difftrt_sensitivity for
%         each fitted stratum, with summary_closure_hash set to the digest
%         of summary_at_fit ('' when that certificate is unavailable, which
%         means "not certified"), so that a view under other summary code
%         can recognize the record as stale. {} when the call failed.
%   The fit certificate is refused ('fit_side_changed_during_run') when the
%   fit side's files differ from those prefit hashed when the run started
%   (GSTATE.fit_files_at_start), so that an edit made during a long run is
%   never attributed to it. One console line announces the sensitivity step
%   with its expected duration.
%   A failure of either step is recorded in
%   out.gamma_difftrt_certificate.errors ('certificate:<identifier>' or
%   'sensitivity:<identifier>'); the other step still runs, and neither
%   changes the qualification. Cost: hashing (well under a second,
%   estimated) and the sensitivity engine (about 8 s per 8,000 draws and
%   stratum for a two-occasion result, unit 8a's measurement; seconds or
%   less for a result with another occasion count, whose records are
%   'not_applicable').
%
%   NEVER THROWS, NEVER DROPS THE RESULT. Every step runs inside try/catch.
%   An internal error becomes an unqualified record with the reason
%   'finalize_error:<identifier>' (listed also in errors), and RELOUT is
%   still returned for saving. If even storing the record fails, RELOUT is
%   returned exactly as received.
%
%   READERS OF out.conv. The three new fields are read by
%   psyrat_gamma_difftrt_certificate (refit history and run-time record, as
%   informational items of the fit certificate) and by
%   psyrat_gamma_difftrt_qualification (the run-time record: the stored
%   default-selection verdict, label_precluded_by, refitted). Nothing else
%   reads them: psyrat_checkconv writes out.conv before them and does not
%   read them; psyrat_diagnostic_lines, psyrat_convergence_notice and
%   psyrat_provenance_lines read named fields only (converged, diagnostics,
%   ndivergent, excluded); psyrat_write_runconfig copies a fixed list of
%   named fields into the sidecar; the gate reads out.conv.data only.
%
%   One console line states the verdict, in two separate parts: whether the
%   result is qualified (with the codes when it is not), and whether
%   anything recorded here precludes a validated label (with what). No
%   random number is drawn and nothing is kept between calls.
%
%   See also PSYRAT_GAMMA_DIFFTRT_PREFIT, PSYRAT_GAMMA_DIFFTRT_POSTFIT,
%   PSYRAT_GAMMA_DIFFTRT_GATE, PSYRAT_GAMMA_DIFFTRT_POLICY.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2 || isempty(gstate)
    %Every other design: unchanged.
    return
end
REL_in = RELout;   %returned as it is if even storing fails

errors = {};
P = [];
try
    P = psyrat_gamma_difftrt_policy();
catch err
    errors{end+1} = ['finalize_error:policy:' local_id(err)];
end

%--- the gate record of the final fit (computed once, in postfit) ----------
G = [];
try
    G = local_get(gstate,'final_gate',[]);
catch err
    errors{end+1} = ['finalize_error:gate_record:' local_id(err)];
end

%--- the refit history -----------------------------------------------------
H = struct();
try
    H = local_history(gstate,P);
catch err
    errors{end+1} = ['finalize_error:history:' local_id(err)];
end

%--- the qualification -----------------------------------------------------
Q = local_empty_qualification();
try
    [Q,qerrors] = local_qualification(RELout,gstate,G,H,P);
    errors = [errors qerrors];
catch err
    errors{end+1} = ['finalize_error:qualification:' local_id(err)];
end
if ~isempty(errors)
    %Any internal error makes every analysis unqualified, with the reason.
    try
        Q = local_force_unqualified(Q,errors);
    catch
        Q = local_force_unqualified(local_empty_qualification(),errors);
    end
end

% EXTENSION POINTS 1 (sensitivity record) and 2 (fit certificate) are filled
% below, AFTER the three records above are stored, because the certificate
% reads them from the result (see "Certificate and sensitivity record").

%--- store; on failure, return the result as received ----------------------
%Only into an existing result struct: a result that is not one (which the
%predicate check of postfit rules out for 15/16) is returned untouched
%rather than turned into a new struct.
if ~(isstruct(RELout) && isscalar(RELout) && isfield(RELout,'out') && ...
        isstruct(RELout.out) && isscalar(RELout.out))
    RELout = REL_in;
    return
end
%The full gate records travel in H.attempts(k).gate; gamma_difftrt_gate
%points to the last one instead of holding it a second time.
GR = local_gate_reference(H,G);
try
    RELout.out.conv.gamma_difftrt_gate = GR;
    RELout.out.conv.gamma_difftrt_refit = H;
    RELout.out.conv.gamma_difftrt_qualification = Q;
catch
    RELout = REL_in;
    return
end

%--- certificate and sensitivity record (unit 9) ----------------------------
%Each step is its own try/catch and changes nothing but its own field, so a
%failure is recorded as a reason and never costs the result.
RELout = local_certificate_and_sensitivity(RELout,gstate);

%--- one console line ------------------------------------------------------
try
    local_print(Q);
catch
    %a summary line is never worth losing a saved result for
end
end

% =========================================================================
% Certificate and sensitivity record (unit 9)
% =========================================================================

function RELout = local_certificate_and_sensitivity(RELout,gstate)
%The two records of the header, each step in its own try/catch. Called only
%after RELout.out has been checked to be a scalar struct.
cert = struct('schema',1,'kind','psyrat_gamma_difftrt_certificate_record', ...
    'fit',[],'summary_at_fit',[],'errors',{cell(1,0)});
try
    %The fit side as hashed when the run started ([] when prefit could not:
    %the certificate is then 'fit_side_not_hashed_at_start').
    cert = psyrat_gamma_difftrt_certificate('record',RELout, ...
        struct('files_at_start',{local_get(gstate,'fit_files_at_start',[])}));
catch err
    cert.errors{end+1} = ['certificate:' local_id(err)];
end
%The summary digest written into every sensitivity record; '' when the
%summary certificate is unavailable ("not certified").
digest = '';
try
    if strcmp(cert.summary_at_fit.status,'complete')
        digest = cert.summary_at_fit.digest;
    end
catch
    digest = '';
end
sens = {};
try
    local_announce_sensitivity(RELout,gstate);
    recs = psyrat_gamma_difftrt_sensitivity(RELout,'all');
    sens = cell(1,numel(recs));
    for k = 1:numel(recs)
        r = recs(k);
        r.summary_closure_hash = digest;
        if isfield(r,'summary_closure_hash_note')
            r.summary_closure_hash_note = ['Summary-side digest of the code installed ' ...
                'when this record was made (psyrat_gamma_difftrt_finalize). ' ...
                'Empty means not certified, never verified.'];
        end
        sens{k} = r;
    end
catch err
    sens = {};
    try
        cert.errors{end+1} = ['sensitivity:' local_id(err)];
    catch
        %cert is not a struct with errors; nothing more can be recorded
    end
end
try
    RELout.out.gamma_difftrt_certificate = cert;
catch
    %a record that cannot be stored is not worth the result
end
try
    RELout.out.gamma_difftrt_sensitivity = sens;
catch
    %as above
end
end

function local_announce_sensitivity(RELout,gstate)
%One console line before the sensitivity step, with its expected duration:
%about 7.9 s per 8,000 draws and stratum for a two-occasion result (unit 8a's
%measured cost of the occasion-prior engine), seconds or less otherwise.
%An estimate, not a promise; printing never fails the step.
try
    ndraws = NaN;
    if isfield(RELout.out,'b') && iscell(RELout.out.b) && ~isempty(RELout.out.b)
        ndraws = size(RELout.out.b{1},1);
    end
    nocc = [];
    if isfield(RELout.out,'nocc') && isnumeric(RELout.out.nocc)
        nocc = RELout.out.nocc(:)';
    end
    ntwo = nnz(nocc == 2);
    seconds = 7.9 * ndraws / 8000 * ntwo;
    if ntwo > 0 && isfinite(seconds)
        fprintf(['\nGamma analysis %d: computing the prior-sensitivity records ' ...
            '(%d stratum/strata with two occasions, %d draws each; expected about ' ...
            '%.0f s).\n'],local_get(gstate,'analysis',NaN),ntwo,ndraws,seconds);
    else
        fprintf(['\nGamma analysis %d: computing the prior-sensitivity records ' ...
            '(no stratum with two occasions; expected a few seconds at most).\n'], ...
            local_get(gstate,'analysis',NaN));
    end
catch
    %a notice is never worth the step
end
end

% =========================================================================
% The history
% =========================================================================

function H = local_history(gstate,P)
attempts = local_get(gstate,'attempts',[]);
H = struct();
H.schema = 1;
H.policy_version = local_get(gstate,'policy_version',NaN);
H.max_doublings = NaN;
H.iteration_ladder = [];
if isstruct(P)
    H.max_doublings = P.refit.max_doublings;
    H.iteration_ladder = P.refit.iteration_ladder;
end
H.analysis = local_get(gstate,'analysis',NaN);
H.interactive = local_get(gstate,'interactive',[]);
H.setting_source = local_get(gstate,'setting_source','');
H.explicit_rule = local_get(gstate,'explicit_rule','');
H.counts_before = local_get(gstate,'counts_before',struct());
H.requested = local_get(gstate,'requested',struct());
H.chains_shipped = local_get(gstate,'chains_shipped',[]);
H.dev_inputs = local_get(gstate,'dev_inputs',struct());
H.attempts = attempts;
H.n_fits = numel(attempts);
H.n_refits = max(numel(attempts) - 1,0);
H.refitted = numel(attempts) > 1;
H.final_decision = local_get(gstate,'final_decision','');
H.final_decision_reason = '';
if isstruct(attempts) && ~isempty(attempts) && isfield(attempts,'decision_reason')
    H.final_decision_reason = attempts(end).decision_reason;
end
H.gate_calls = local_get(gstate,'gate_calls',NaN);
H.final_gate_seconds = NaN;
T = local_get(gstate,'final_gate_timing',[]);
if isstruct(T) && isscalar(T) && isfield(T,'seconds') && isstruct(T.seconds) && ...
        isfield(T.seconds,'total') && isnumeric(T.seconds.total) && isscalar(T.seconds.total)
    H.final_gate_seconds = double(T.seconds.total);
end
end

function GR = local_gate_reference(H,G)
%The reference stored as out.conv.gamma_difftrt_gate (see the header). G is
%the final record postfit kept; it is stored here only when the history
%does not hold it. Never throws.
GR = struct('schema',1,'stored_in','out.conv.gamma_difftrt_refit.attempts', ...
    'attempt',NaN,'found',false,'record',[]);
try
    attempts = local_get(H,'attempts',[]);
    if isstruct(attempts) && ~isempty(attempts) && isfield(attempts,'gate')
        GR.attempt = numel(attempts);
        GR.found = ~isempty(attempts(end).gate);
    end
catch
    GR.found = false;
end
if ~GR.found
    GR.record = G;
end
end

% =========================================================================
% The qualification
% =========================================================================

function Q = local_empty_qualification()
%Nothing qualified until shown otherwise.
A = struct('applicable',false,'gate_passed',false,'gate_status','unavailable', ...
    'gate_evaluable',false,'qualified',false,'codes',{{}},'reasons',{{}}, ...
    'mean_not_certified',struct('count',NaN,'count_at_kind',nan(1,3), ...
    'quantities',{{}}));
Q = struct('schema',1,'policy_version',NaN,'analysis','','driving_analysis',NaN, ...
    'selection',struct(),'qualified',false,'analysis15',A,'analysis16',A, ...
    'early_check_passed',false,'n_fits',0,'n_refits',0,'refitted',false, ...
    'final_decision','','final_decision_reason','','setting_source','', ...
    'sampler_matches_shipped',false,'sampler_mismatches',{{}}, ...
    'dev_inputs',struct('fixed_centers',false,'fixed_centers_value',[], ...
    'wall_cap_set',false,'wall_cap_values',{{}}), ...
    'priors_default',[],'label_preconditions_met',false, ...
    'label_precluded_by',{{}},'errors',{{}});
end

function [Q,errors] = local_qualification(RELout,gstate,G,H,P)
errors = {};
Q = local_empty_qualification();
Q.policy_version = local_get(gstate,'policy_version',NaN);
Q.analysis = local_get(gstate,'analysis_name','');
Q.driving_analysis = local_get(gstate,'analysis',NaN);
if isstruct(G) && isscalar(G) && isfield(G,'selection')
    Q.selection = G.selection;
end
Q.n_fits = local_get(H,'n_fits',0);
Q.n_refits = local_get(H,'n_refits',0);
Q.refitted = local_get(H,'refitted',false);
Q.final_decision = local_get(H,'final_decision','');
Q.final_decision_reason = local_get(H,'final_decision_reason','');
Q.setting_source = local_get(gstate,'setting_source','');

%Early check of the final fit (psyrat_checkconv).
try
    c = RELout.out.conv;
    Q.early_check_passed = isfield(c,'converged') && isequal(c.converged,1);
catch err
    errors{end+1} = ['finalize_error:early_check:' local_id(err)];
end

%Development-only inputs: what was asked for (gstate) and what was fitted
%(the priors the engine merged, REL.priors).
D = local_get(gstate,'dev_inputs',struct());
fc_value = local_get(D,'fixed_centers_value',[]);
try
    if isfield(RELout,'priors') && isstruct(RELout.priors) && isscalar(RELout.priors) && ...
            isfield(RELout.priors,'gamma') && isstruct(RELout.priors.gamma) && ...
            isscalar(RELout.priors.gamma) && ...
            isfield(RELout.priors.gamma,'dynamic_trt_fixed_centers') && ...
            ~isempty(RELout.priors.gamma.dynamic_trt_fixed_centers)
        fc_value = RELout.priors.gamma.dynamic_trt_fixed_centers;
    end
catch err
    errors{end+1} = ['finalize_error:fixed_centers:' local_id(err)];
end
fixed_centers = isequal(local_get(D,'fixed_centers',false),true) || ~isempty(fc_value);
caps = {};
if isequal(local_get(D,'wall_cap_set',false),true)
    caps{end+1} = local_text(local_get(D,'wall_cap_value',''));
end
attempts = local_get(H,'attempts',[]);
if isstruct(attempts) && isfield(attempts,'wall_cap_value')
    for k = 1:numel(attempts)
        v = local_text(attempts(k).wall_cap_value);
        if ~isempty(v)
            caps{end+1} = v; %#ok<AGROW>
        end
    end
end
caps = unique(caps,'stable');
Q.dev_inputs = struct('fixed_centers',fixed_centers,'fixed_centers_value',{fc_value}, ...
    'wall_cap_set',~isempty(caps),'wall_cap_values',{caps});

%Per analysis.
names = {'analysis15','analysis16'};
for a = 1:2
    A = Q.(names{a});
    if isstruct(G) && isscalar(G) && isfield(G,names{a}) && isstruct(G.(names{a}))
        g = G.(names{a});
        A.applicable = isequal(local_get(g,'applicable',false),true);
        A.gate_status = local_text(local_get(g,'status',''));
        A.gate_evaluable = isequal(local_get(g,'evaluable',false),true);
        %A pass counts only when the gate was evaluable (3.2, "Nothing
        %unavailable counts as a pass").
        A.gate_passed = isequal(local_get(g,'passed',false),true) && A.gate_evaluable;
        A.codes = local_cellstr(local_get(g,'codes',{}));
        A.reasons = local_cellstr(local_get(g,'reasons',{}));
        %The quantities whose mean the gate did not certify (owner ruling 1
        %of 2026-11-20). They do not enter qualified; they are copied so
        %that a qualified result never hides them.
        A.mean_not_certified = local_mean_not_certified(g);
        if isequal(local_get(g,'passed',false),true) && ~A.gate_evaluable
            A.reasons{end+1} = 'gate_not_evaluable';
            A.codes{end+1} = 'gate_not_evaluable';
        end
    else
        %No readable gate record: applicable as the result says, failed.
        A.applicable = (a == 1) || isequal(Q.driving_analysis,16);
        A.reasons = {'gate_record_missing'};
        A.codes = {'gate_record_missing'};
    end
    if ~A.applicable
        A.qualified = false;
        A.reasons = {'not_applicable'};
        A.codes = {'not_applicable'};
    else
        %Numerical qualification only: the gate and the early check. How the
        %run was set up (development-only inputs, user priors, sampler
        %settings) is recorded in label_precluded_by below, not here.
        A.qualified = A.gate_passed && Q.early_check_passed;
        if a == 2 && A.gate_passed && ~Q.analysis15.gate_passed
            %The analysis-16 set contains the analysis-15 set, so a 16 pass
            %with a 15 non-pass is an inconsistent record, not a pass.
            A.qualified = false;
            A.reasons{end+1} = 'analysis15_gate_not_passed';
            A.codes{end+1} = 'analysis15_gate_not_passed';
        end
        if ~Q.early_check_passed
            A.reasons{end+1} = 'early_check_failed';
            A.codes{end+1} = 'early_check_failed';
        end
        A.codes = unique(A.codes,'stable');
    end
    Q.(names{a}) = A;
end
%Hardening, for the DRIVING analysis only: it is qualified only when postfit
%also categorized the final fit as 'passed'. On every path of postfit's
%decision table a final fit whose driving gate passed and was evaluable,
%with an early check that passed, has the category 'passed' (postfit derives
%both from the same record), so this changes nothing there. It catches a run
%record in which the two disagree, such as a postfit error after a passing
%gate (category 'unevaluable', reason 'postfit_error:...'), whose header
%says the result is marked unqualified. The non-driving analysis 15 of an
%analysis-16 run is not affected: its category is not recorded, and its own
%gate may pass while the run's driving gate failed.
if isequal(Q.driving_analysis,16)
    drv = 'analysis16';
else
    drv = 'analysis15';
end
A = Q.(drv);
if A.applicable && A.qualified
    lastcat = '';
    if isstruct(attempts) && ~isempty(attempts) && isfield(attempts,'gate_category')
        lastcat = local_text(attempts(end).gate_category);
    end
    if ~strcmp(lastcat,'passed')
        if isempty(lastcat)
            lastcat = 'unavailable';
        end
        A.qualified = false;
        A.reasons{end+1} = ['final_fit_category_not_passed:' lastcat];
        A.codes{end+1} = 'final_fit_category_not_passed';
        Q.(drv) = A;
    end
end
Q.qualified = Q.(drv).qualified;

%Shipped setting, by value.
try
    Q.sampler_mismatches = local_sampler_mismatches(RELout,attempts,P);
catch err
    Q.sampler_mismatches = {['sampler_check_error:' local_id(err)]};
end
Q.sampler_matches_shipped = isempty(Q.sampler_mismatches);

%Priors (the development-only field set aside, which is recorded above).
try
    if isfield(RELout,'priors') && isstruct(RELout.priors) && isscalar(RELout.priors)
        pr = RELout.priors;
        if isfield(pr,'gamma') && isstruct(pr.gamma) && isscalar(pr.gamma) && ...
                isfield(pr.gamma,'dynamic_trt_fixed_centers')
            pr.gamma = rmfield(pr.gamma,'dynamic_trt_fixed_centers');
        end
        Q.priors_default = isequal(pr,psyrat_default_priors());
    end
catch err
    errors{end+1} = ['finalize_error:priors:' local_id(err)];
end

%What rules a validated label out (inputs to the view-time label).
L = {};
if fixed_centers
    L{end+1} = 'development_only_input:fixed_centers';
end
if Q.dev_inputs.wall_cap_set
    L{end+1} = 'development_only_input:wall_cap';
end
if ~Q.sampler_matches_shipped
    L{end+1} = 'sampler_setting_not_shipped';
end
if isempty(Q.priors_default)
    L{end+1} = 'priors_unrecorded';
elseif ~Q.priors_default
    L{end+1} = 'user_supplied_priors';
end
Q.label_precluded_by = L;
Q.label_preconditions_met = isempty(L);
end

function M = local_mean_not_certified(g)
%Count and names of the gated quantities whose mean is not certified, from
%one analysis of the gate record (psyrat_gamma_difftrt_gate,
%analysisNN.mean_not_certified). The count stays NaN, "unknown", when the
%record holds no readable count; it is never defaulted to zero, because
%zero would read as "every mean is certified".
M = struct('count',NaN,'count_at_kind',nan(1,3),'quantities',{{}});
m = local_get(g,'mean_not_certified',[]);
if isstruct(m) && isscalar(m)
    n = local_num(local_get(m,'count',[]));
    if ~isempty(n)
        M.count = n;
    end
    %Per coefficient kind (CE, CS, CES); NaN where the record holds no
    %usable triple, and for a kind the gate did not evaluate.
    c = local_get(m,'count_at_kind',[]);
    if isnumeric(c) && isreal(c) && numel(c) == 3
        M.count_at_kind = reshape(double(c),1,3);
    end
    M.quantities = local_cellstr(local_get(m,'quantities',{}));
end
end

function M = local_sampler_mismatches(RELout,attempts,P)
%Every way in which the run departs from the shipped setting, by value.
M = {};
if ~isstruct(P)
    M{end+1} = 'policy_unavailable';
    return
end
S = P.sampler;
ladder = P.refit.iteration_ladder;
if ~isstruct(attempts) || isempty(attempts)
    M{end+1} = 'no_fit_recorded';
    return
end
if numel(attempts) > size(ladder,1)
    M{end+1} = 'more_fits_than_the_policy_allows';
end
seeds = {};
captured = zeros(1,0);
for k = 1:numel(attempts)
    a = attempts(k);
    row = ladder(min(k,size(ladder,1)),:);
    tag = sprintf('fit%d',k);
    M = local_compare(M,a.num_warmup,row(1),['num_warmup:' tag]);
    M = local_compare(M,a.num_samples,row(2),['num_samples:' tag]);
    seeds{end+1} = a.seed; %#ok<AGROW>
    args = a.sampler_args;
    if ~iscell(args) || isempty(args)
        M{end+1} = ['sampler_args_unavailable:' tag]; %#ok<AGROW>
        continue
    end
    %Every FITTED stratum must have its captured arguments: a stratum absent
    %from the capture altogether is as unavailable as an empty entry.
    ns = NaN;
    if isfield(a,'nstrata')
        ns = local_num(a.nstrata);
    end
    if isempty(ns) || ~isfinite(ns)
        M{end+1} = ['strata_count_unavailable:' tag]; %#ok<AGROW>
    else
        for s = numel(args) + 1:ns
            M{end+1} = sprintf('sampler_args_unavailable:%s:stratum%d',tag,s); %#ok<AGROW>
        end
    end
    for s = 1:numel(args)
        g = args{s};
        st = sprintf('%s:stratum%d',tag,s);
        if ~isstruct(g) || ~isscalar(g)
            M{end+1} = ['sampler_args_unavailable:' st]; %#ok<AGROW>
            continue
        end
        M = local_compare(M,local_get(g,'adapt_delta',[]),S.adapt_delta,['adapt_delta:' st]);
        M = local_compare(M,local_get(g,'max_treedepth',[]),S.max_treedepth,['max_treedepth:' st]);
        M = local_compare(M,local_get(g,'init',[]),S.init_radius,['init:' st]);
        M = local_compare(M,local_get(g,'nchains',[]),S.nchains,['nchains:' st]);
        M = local_compare(M,local_get(g,'num_warmup',[]),row(1),['args_num_warmup:' st]);
        M = local_compare(M,local_get(g,'num_samples',[]),row(2),['args_num_samples:' st]);
        M = local_compare(M,local_get(g,'threads_per_chain_requested',[]), ...
            S.withinchain,['threads_per_chain_requested:' st]);
        nt = local_get(g,'num_threads',[]);
        if ~isempty(nt) && ~isequal(local_num(nt),1)
            M{end+1} = ['num_threads:' st]; %#ok<AGROW>
        end
        %The seed CmdStan was given, as the capture recorded it.
        sd = local_num(local_get(g,'seed',[]));
        if isempty(sd)
            M{end+1} = ['seed_unavailable:' st]; %#ok<AGROW>
        else
            captured(end+1) = sd; %#ok<AGROW>
        end
    end
end
%The same seed for every fit of a run (3.3, "Seeds"), judged from the
%evidence: one captured value over every fit and stratum (a fit or stratum
%without one is listed above), and the stamped requests agree as well.
if numel(unique(captured)) > 1
    M{end+1} = 'seed_changed_between_fits:captured';
end
if numel(seeds) > 1 && ~all(cellfun(@(x) isequal(x,seeds{1}),seeds))
    M{end+1} = 'seed_changed_between_fits:requested';
end
%CmdStan's own echo of the final fit's arguments (the capture's
%args_echo). Only an echo that was CHECKED for every chain and found no
%disagreement is clean: an echo that could not be checked (checked absent,
%empty, or false for a chain) is its own mismatch. On a fit read by the
%bundled MatlabStan every chain's header holds CmdStan's '# key = value'
%echo (read_stan_csv keeps the leading '#' lines; StanFit stores them in
%sim.user_data), so a healthy fit is checked for every chain; see the
%delivery report for the cases in which it is not.
D = {};
if isfield(RELout,'out') && isstruct(RELout.out) && isfield(RELout.out,'sampler_diag') && ...
        iscell(RELout.out.sampler_diag)
    D = RELout.out.sampler_diag;
end
for s = 1:numel(D)
    d = D{s};
    if ~(isstruct(d) && isscalar(d) && isfield(d,'args_echo') && isstruct(d.args_echo) && ...
            isscalar(d.args_echo))
        M{end+1} = sprintf('sampler_args_echo_unchecked:stratum%d',s); %#ok<AGROW>
        continue
    end
    e = d.args_echo;
    if ~isfield(e,'checked') || isempty(e.checked) || ~all(logical(e.checked(:))) || ...
            ~isfield(e,'mismatches')
        M{end+1} = sprintf('sampler_args_echo_unchecked:stratum%d',s); %#ok<AGROW>
    elseif ~isempty(e.mismatches)
        M{end+1} = sprintf('sampler_args_echo_mismatch:stratum%d',s); %#ok<AGROW>
    end
end
end

function M = local_compare(M,value,target,tag)
%Append TAG unless VALUE is a number equal to TARGET; an absent value is
%recorded as unavailable.
v = local_num(value);
if isempty(v)
    M{end+1} = [tag ':unavailable'];
elseif ~isequal(v,target)
    M{end+1} = tag;
end
end

function v = local_num(x)
%A real scalar as a double, or [] for anything else.
v = [];
if (isnumeric(x) || islogical(x)) && isscalar(x) && isreal(x)
    v = double(x);
end
end

function Q = local_force_unqualified(Q,errors)
Q.errors = [local_cellstr(Q.errors) errors];
for name = {'analysis15','analysis16'}
    A = Q.(name{1});
    A.qualified = false;
    A.reasons = [local_cellstr(A.reasons) errors];
    A.codes = unique([local_cellstr(A.codes) {'finalize_error'}],'stable');
    Q.(name{1}) = A;
end
Q.qualified = false;
end

function local_print(Q)
if isequal(Q.driving_analysis,16)
    A = Q.analysis16;
else
    A = Q.analysis15;
end
if Q.qualified
    verdict = 'qualified';
    %A qualified result can hold quantities whose mean is not certified
    %(owner ruling 1 of 2026-11-20); the line must say so.
    %The count is of table ROWS (the line goes on to say "at the default
    %selection"). For analysis 16 a participant quantity is one row per
    %coefficient kind, so the line also gives the number per kind, which is
    %what a table of one kind holds. An unknown count is said to be
    %unknown: silence would read as "none".
    n = A.mean_not_certified.count;
    if ~(isnumeric(n) && isscalar(n) && isfinite(n))
        verdict = 'qualified (the number of means not certified is unknown)';
    elseif n > 0
        noun = 'rows';
        if n == 1
            noun = 'row';
        end
        detail = 'tail k';
        c = A.mean_not_certified.count_at_kind;
        if isequal(Q.driving_analysis,16) && isnumeric(c) && numel(c) == 3 && all(isfinite(c))
            detail = sprintf('tail k; %d/%d/%d by coefficient kind CE/CS/CES',c(1),c(2),c(3));
        end
        verdict = sprintf('qualified, with the mean of %d gated %s marked not certified (%s)', ...
            n,noun,detail);
    end
else
    verdict = sprintf('unqualified (%s)',local_list(A.codes));
end
refits = 'not refitted';
if Q.refitted
    refits = sprintf('refitted %d time(s)',Q.n_refits);
end
width = '';
if isstruct(Q.selection) && isfield(Q.selection,'CI') && isnumeric(Q.selection.CI) && ...
        isscalar(Q.selection.CI)
    width = sprintf(' (%g%% intervals)',100 * Q.selection.CI);
end
%The label table assigns no analysis a validated label, so the line does not
%speak of one. What would preclude it stays in the record (label_precluded_by).
fprintf('\nGamma analysis %d: %s at the default selection%s; %s.\n', ...
    Q.driving_analysis, verdict, width, refits);
end

% =========================================================================
% Small helpers
% =========================================================================

function txt = local_list(c)
c = local_cellstr(c);
if isempty(c)
    txt = 'no reason recorded';
    return
end
txt = strjoin(c(1:min(6,numel(c))),', ');
if numel(c) > 6
    txt = sprintf('%s, and %d more',txt,numel(c) - 6);
end
end


function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function c = local_cellstr(v)
c = {};
if ischar(v)
    c = {v};
elseif isstring(v)
    c = cellstr(v(:)');
elseif iscell(v)
    keep = cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),v);
    c = cellfun(@char,v(keep),'UniformOutput',false);
    c = reshape(c,1,[]);
end
end

function txt = local_text(v)
if ischar(v)
    txt = v;
elseif isstring(v) && isscalar(v)
    txt = char(v);
else
    txt = '';
end
end

function id = local_id(err)
id = err.identifier;
if isempty(id)
    id = 'no_identifier';
end
end
