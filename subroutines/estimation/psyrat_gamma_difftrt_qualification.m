function L = psyrat_gamma_difftrt_qualification(REL,sel,opts)
%PSYRAT_GAMMA_DIFFTRT_QUALIFICATION The label a Gamma 15/16 result may show, resolved at view time.
%   L = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION(REL) resolves, for the result REL
%   at the default selection, the label each analysis it contains may
%   display: analysis 15 for an analysis-15 result, analyses 15 and 16 for
%   an analysis-16 result (whose gated set contains the analysis-15 set).
%   L = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION(REL,SEL) does so for the
%   displayed selection SEL. L = ...(REL,SEL,OPTS) takes options (below).
%   The current table assigns no maturity label. For a valid request the
%   applicable entry has label '' and status 'not_assigned'. Missing or
%   damaged records never establish a pass. Fit-time numerical checks are
%   reported separately by psyrat_gamma_difftrt_gate_lines.
%   K = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION('result_key',REL) returns the
%   identity of the result REL that every resolved label carries as
%   L.result_key (unit 9b; external review u09, finding 2): the SHA-256
%   (psyrat_canonical_digest) of the analysis name and the per-stratum
%   fingerprints of the b draws the capture stored
%   (out.draw_index{s}.fingerprint). It tells results apart, so that a
%   carrier (psyrat_provenance_lines) prints a label only for the result it
%   was resolved for; binding the certificate to the draws remains
%   local_draws_bound's task. '' for a result without a readable draw index
%   (a legacy result), whose carriers then accept no label.
%   TF = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION('label_current',L,REL) returns
%   logical true when the label L, resolved earlier by this function, may
%   be printed for the result REL as REL and the installed code are now,
%   and false otherwise (second review of 999267d, findings 4 and 7; the
%   independent review of the fix, M1). Every carrier that prints a label
%   resolved earlier asks it (psyrat_provenance_lines, and the display
%   carriers). Never throws; any failure gives false.
%     - A label in which no analysis shows a validated label (status
%       'validated_label') claims nothing a later change could make false:
%       true, and nothing is hashed.
%     - A label that shows a validated label gives true only when ALL of:
%       (1) its result_key equals the key of REL (cheap; 'result_key');
%       (2) the installed summary certificate is complete and its digest
%           equals the one the label was resolved with
%           (L.certificates.summary_digest), so the summary code that
%           computed the displayed numbers is unchanged (an edit, a path
%           change; a label resolved with the 'root' test seam never
%           matches the installed code and gives false);
%       (3) the binding digest of REL as it is now (local_binding_digest:
%           the gate-input record, which includes the VALUES of every
%           per-draw field the gate reads, and the stored qualification
%           and certificate records, out.conv.gamma_difftrt_qualification
%           and out.gamma_difftrt_certificate) equals
%           L.bound_gate_inputs_digest;
%       (4) for a label resolved under the READING SWITCH (it carries a
%           non-empty L.certificates.installed_fit_files_digest, which
%           step 2b sets only when the switch is on), the files digest of
%           the installed fit side ('fit_files' certificate) is complete
%           and equals that digest (pre-freeze review, A1).
%     COST for a validated label: one summary-side hash and one gate-input
%     digest (psyrat_gamma_difftrt_certificate, COST: up to a few seconds for
%     a large analysis-16 result); under the reading switch, also one hash of
%     the fit side (about 2.8 MB in about 105 files at the commit this was
%     written on, estimated 0.1 to 0.5 s; nothing is cached between calls,
%     psyrat_gamma_difftrt_certificate keeps no state).
%     NOT CHECKED: the label table. A label withdrawn or changed in the
%     table after it was resolved is not withdrawn here; it reaches a
%     carrier through a new resolution (the viewer asks the resolver again
%     when it displays a summary, also on a cache hit). Reading the table
%     here would also make every carrier's question a read of the table,
%     which the tests use to count label resolutions (pre-freeze review, C6
%     and A5: left as a documented limit).
%   C = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION('stored_record_check',REL,OPTS)
%   takes the optional OPTS.gate_inputs below (unit 9b, round 2).
%   C = PSYRAT_GAMMA_DIFFTRT_QUALIFICATION('stored_record_check',REL)
%   resolves no label. It says whether the verdict stored at fit time
%   (out.conv.gamma_difftrt_qualification) still belongs to REL as it is now
%   and to the installed summary code, by the three record checks that step
%   3(a) below makes before it reuses that verdict: the fit certificate is
%   bound to these b draws (local_draws_bound), the installed summary
%   certificate equals the one recorded at fit time (as step 2b computes
%   same_summary_as_fit), and the gate's non-draw inputs are as at fit time
%   (local_same_gate_inputs); and, as local_reuse requires of the stored
%   verdict, that the record's own selection (out.conv.
%   gamma_difftrt_qualification.selection) is the default one
%   (local_selection, an empty surface target read as population-marginal,
%   local_is_default for the result's DRIVING analysis: for an
%   analysis-16 result the participant kinds must be all three, as step
%   3(a) requires before it reuses a stored analysis-16 verdict for the
%   default selection; a stored selection with a malformed field is not the
%   default). The label table, the validated digests, the run-time
%   preclusions and the DISPLAYED selection play no part. It hashes the
%   summary side once (see psyrat_gamma_difftrt_certificate, COST) and never
%   evaluates the gate. Used by the displays (psyrat_gamma_difftrt_gate_lines)
%   so that they never show a stored verdict this resolver would refuse to
%   reuse. Output C, scalar struct, never throws: schema 1; applicable
%   (a Gamma 15/16 result); record_present (a schema-1 run-time record);
%   certificate_present (a schema-1 certificate record); draws_bound,
%   summary_same_as_fit, gate_inputs_same, stored_selection_default (true,
%   false, or [] when not checked); belongs (the record is present and all
%   four checks are true); summary_digest (the installed summary
%   certificate's digest this check hashed, '' when unavailable or not
%   reached); reasons (cellstr, the resolver's own
%   reason codes: qualification_record_missing, fit_certificate_missing,
%   fit_certificate_schema_unsupported,
%   fit_certificate_not_bound_to_these_draws,
%   summary_certificate_unavailable, summary_at_fit_unavailable,
%   summary_changed_since_fit, stored_verdict_gate_inputs_unrecorded,
%   stored_verdict_gate_inputs_unreadable, stored_verdict_gate_inputs_changed,
%   stored_verdict_gate_inputs_earlier_definition (a record made under the
%   schema-1 definition, before unit 9b),
%   stored_verdict_selection_unrecorded, stored_verdict_selection_malformed,
%   stored_verdict_not_default_selection,
%   not_gamma_difftrt, stored_record_check_error:<identifier>).
%
%   HISTORICAL LABEL RULE (release specification R4_SPEC_CONSOLIDATED.md, revision of
%   2026-11-19, section 3.4, "When a result shows the table's label"):
%       "Only if its fit certificate and the installed summary certificate
%       both equal the validated ones (Ruling 3; Instr. 7), its gate passes
%       for the displayed selection (section 3.2), and no development-only
%       input, user-supplied prior, or user-supplied sampler setting was
%       used (D7 s.3; Eng. default). Every other result shows
%       Development-only or unqualified with the reason."
%   The label is resolved here, at view time, and is NEVER written into
%   the result. Version-2 target stamps carry no maturity field. Version-1
%   records preserve their fit-time label. Each analysis is resolved on its own table entry,
%   its own gate and its own validated digests (Spec 1.1, choice 3; Spec 9:
%   "a failure of analysis 16 is not hidden behind the gate of analysis
%   15"), so for an analysis-16 result analysis 15 can keep a label that
%   analysis 16 loses.
%
%   ORDER OF THE CHECKS, AND WHAT EACH COSTS. For each applicable analysis:
%     1. THE TABLE (psyrat_gamma_difftrt_label_table). If it says
%        'development_only', the result shows Development-only with the
%        reason 'label_table:development_only' and NOTHING ELSE IS DONE:
%        no file is hashed and the gate is never evaluated for that label.
%        The current empty table likewise requests no label evaluation.
%        An entry that names Supported or Experimental but is INCOMPLETE
%        (pre-freeze review, C2: its text is empty, a required region
%        bound is not set, or the table's record is empty; label table
%        header, A COMPLETE ENTRY) is treated the same way: Development-
%        only with one reason 'label_entry_incomplete:<part>' per missing
%        part ('text', 'record', 'region.<dimension>'), and nothing else
%        is done.
%     2. PROVENANCE, all of it, before any gate verdict is sought. The
%        checks that need no hashing come first, and the installed code is
%        hashed only if some analysis passes them:
%          the stored run-time record exists
%            (out.conv.gamma_difftrt_qualification, schema 1);
%          the stored certificate record exists
%            (out.gamma_difftrt_certificate, schema 1), its fit certificate
%            is complete, was made from the installed tree (root_source
%            'installed', never the test seam's copied tree), its digest is
%            one of validated_fit_digest, and it is BOUND TO THESE DRAWS: the
%            fingerprint of every stratum's stored b draws equals the one the
%            certificate recorded (psyrat_gamma_difftrt_chainorder computes
%            both). See WHAT THE BINDING PROTECTS AGAINST below;
%          the summary certificate of the INSTALLED code is complete and its
%            digest is one of validated_summary_digest (one hashing of the
%            summary side per call; see psyrat_gamma_difftrt_certificate,
%            COST). A table entry may list several digests (a cellstr): the
%            original certificate and any certificate re-issued after the
%            renewal battery passed (Ruling 3), so that results fitted
%            before a re-issue keep their provenance;
%          nothing recorded at run time precludes a validated label
%            (label_precluded_by of the run-time record: a development-only
%            input, user-supplied priors, a sampler setting other than the
%            shipped one, threading, an unrecorded prior). A result fitted
%            with user-supplied priors or sampler settings "never shows a
%            validated label" (engineering default recorded in
%            RULINGS_20261119.md).
%          OPTIONAL, off by default: the files of the installed fit side
%            are one of the table's validated_fit_files_digest, when the
%            label table sets require_installed_fit_side (see READING SWITCH
%            below).
%        Any failure gives Development-only with the reasons of every check
%        that was made. The checks on the installed code are made only when
%        some analysis passed the checks that need no hashing; once made,
%        their reasons are reported for every analysis. A result that fails
%        the cheap checks for every analysis is never hashed, so its reasons
%        name no installed-code check.
%     3. THE GATE AT THE DISPLAYED SELECTION, only when provenance passed.
%        In this order of preference:
%        (a) THE VERDICT STORED AT FIT TIME (run-time record, field
%            analysis15/analysis16.qualified), reused ONLY when the
%            displayed selection is the policy's default selection, the
%            stored verdict was itself computed at the default selection,
%            and the installed summary digest equals the summary digest
%            recorded at fit time (out.gamma_difftrt_certificate.
%            summary_at_fit), AND the gate's non-draw inputs are the ones it
%            read at fit time: the digest psyrat_gamma_difftrt_certificate
%            ('gate_inputs') computes now equals the one finalize stored with
%            the certificate record (out.gamma_difftrt_certificate.gate_inputs;
%            the list of inputs, with file:line, is in the certificate's
%            header, THE GATE'S NON-DRAW INPUTS). Otherwise the stored verdict
%            is not reused, with its own reason
%            ('stored_verdict_gate_inputs_changed', '..._unrecorded' for a
%            record without the digest, '..._unreadable' when the digest
%            cannot be computed now), and (b) or (c) applies. Under those
%            conditions the gate reads the same b draws (bound to the
%            certificate), the same non-draw inputs and the same code at the
%            same selection, so it returns the same verdict; the other
%            per-draw arrays remain the documented limit of WHAT THE BINDING
%            PROTECTS AGAINST (approved by the orchestrating session,
%            2026-11-20, option A of the unit-9 round-4 report). For analysis 16 a stored PASS also
%            covers a displayed SUBSET of the three participant kinds
%            (reading 4, a reading of the orchestrating session of
%            2026-11-20, to be confirmed by the maintainer; the argument is
%            in local_reuse); a stored FAIL only the same set. Analysis 15
%            of an analysis-16 result at such a subset reuses its stored
%            verdict only when the stored analysis-16 verdict passed
%            (local_reuse gives the reason);
%        (b) otherwise THE GATE IS EVALUATED (psyrat_gamma_difftrt_gate with
%            ngrid = 2; the gate's corners are the first and last node of
%            each axis for any ngrid of 2 or more, gate header "ngrid",
%            so the verdict does not depend on the grid and 2 is the
%            cheapest; about 60 to 100 s for an analysis-16 result with 150
%            participants), at most once per call and shared by both
%            analyses, unless OPTS.allow_gate is false;
%        (c) with OPTS.allow_gate false and no reusable verdict, the
%            verdict is unknown: Development-only with
%            'gate_not_evaluated_for_selection'.
%        A gate record computed elsewhere is NOT accepted: the gate record
%        carries no fingerprint of the draws it was computed from, so it
%        could not be bound to this result.
%        "Numerically qualified" for a gate evaluated here means: the gate
%        of this analysis passed and was evaluable at the displayed
%        selection, for analysis 16 also the analysis-15 gate of the same
%        evaluation, and, from the stored run-time record, the early check
%        of the final fit passed, the record does not list
%        'final_fit_category_not_passed' among this analysis's codes, and
%        it recorded no error while it was built (its errors field is
%        empty). The last two are the record's own selection-independent
%        reasons for "unqualified" (pre-freeze review, A3). A gate that
%        fails, or a record that fails one of these, shows status
%        'unqualified' with the reason codes.
%     4. THE TESTED REGION. When the table sets bounds, the stored design of
%        every fitted stratum is compared with them; a result outside them
%        keeps its label and carries the outside-region notice (Spec 2:
%        Supported does not mean "anything about designs outside the tested
%        region of section 9, which carry a notice"; Spec 9, "Tested
%        region"). When the bounds are set but the stored design cannot be
%        read, region_unchecked is true and the carriers print a distinct
%        "tested region could not be checked" notice. The notice is computed
%        whatever the label; the carriers decide where it is printed.
%   WHICH SOURCE GAVE THE VERDICT is visible in qualification_source
%   ('stored_fit_verdict', 'gate_evaluated', 'not_evaluated'), and
%   L.gate_calls counts the gate evaluations of this call (0 or 1).
%
%   READING SWITCH (label table field require_installed_fit_side, default
%   false; reading 2, its default a reading of the orchestrating session of
%   2026-11-20, to be confirmed by the maintainer). The texts admit two
%   readings of what a later fit-side edit does to results fitted before it.
%   Spec 3.4, the operative rule: "Only if its fit certificate and the
%   installed summary certificate both equal the validated ones" (earlier
%   results keep their fit provenance; the default). Ruling 3: "Any later
%   edit to a closure file returns analyses 15/16 to Development-only until
%   the certificate is re-issued" (every result). With the switch on, the
%   files of the INSTALLED fit side ('fit_files' certificate, files_digest)
%   must also be one of the table entry's validated_fit_files_digest, a list
%   like the other validated digests, at the cost of hashing the fit side
%   (about 2.7 MB) at every resolution. The comparison is with the TABLE,
%   not with the result's own stored files: after an edit, every result is
%   Development-only; once the renewal battery approves a re-issue and the
%   re-issued files digest is added to the list, results fitted before the
%   edit regain their label ("until the certificate is re-issued"). An empty
%   list with the switch on accepts nothing
%   ('label_table_fit_files_digest_missing').
%
%   WHAT THE BINDING PROTECTS AGAINST. The fit certificate binds the CODE
%   (every file of the fit side, whole) and the stored b DRAWS (their
%   fingerprint, recomputed here). It protects against code changes and
%   against honest mistakes (a result whose b draws were trimmed, permuted,
%   or taken from another fit). It does NOT protect against deliberate
%   replacement of other stored fields in a saved result: a copy of a
%   result with any of the following replaced keeps its certificate and,
%   if the gate is evaluated, the gate measures the replaced values. The
%   unbound fields of REL.out that decide reported numbers are the VALUES
%   of b_sigma, b_dim, b_sigma_dim, sd_id, cor_id, sd_trl, sd_occ, sd_tid,
%   sd_oid, sd_to, cor_t, cor_o, cor_pt, cor_po, cor_ot, er_var_ss1,
%   er_var_ss2, joint_log_lik and joint_log_lik_event (the gate reads the
%   last two directly), and of ssinfo, dimz, ntrials_ev, nocc and the target
%   stamp gamma_difftrt_target. A stored verdict is reused only while the
%   gate-input digest is unchanged, which holds the non-draw fields and the
%   presence, class, size AND VALUES of every per-draw field (step 3(a);
%   values since unit 9b): a removed, reshaped or changed field blocks reuse,
%   although the certificate itself stays (it binds the code and b). The stored records conv.gamma_difftrt_qualification
%   and gamma_difftrt_certificate are themselves unsigned. Per-field
%   fingerprints were considered and not added (orchestrating session,
%   2026-11-20). The one copy the toolbox itself makes with replaced fields,
%   the alternative-prior copy of psyrat_gamma_difftrt_sensitivity_table
%   (local_replace), carries no certificate (it is removed there), so it
%   resolves to Development-only at once, and it is never returned or saved.
%
%   DEFAULT SELECTION (policy, P.default_selection and P.participant_table;
%   Spec 3.2: 95% intervals, the default projection, all three coefficient
%   kinds):
%     CI              0.95
%     obs             [] (production's per-event trial-count rule)
%     nocc            [] or 1. The summary resolves [] to one occasion
%                     (psyrat_dynrel_summary.m, local_resolve_gamma_difftrt_
%                     nocc: "if isempty(nocc_in) nocc = 1") and an explicit
%                     1 to round(1) = 1, so the projection is the same.
%     surface_target  '' or 'population_marginal' after resolution against
%                     the stored target stamp (an empty request takes the
%                     stamp's target, as the summary does)
%     reltype         analysis 16 only: the set {1,2,3}. For analysis 15 the
%                     participant kinds play no part (the gate of analysis 15
%                     does not depend on them, gate header "reltype").
%   A narrower participant selection (one kind) is not the default, but a
%   stored PASS at all three kinds covers it (reading 4, local_reuse); a
%   stored FAIL does not, and the gate is then evaluated or the verdict is
%   unknown.
%
%   INPUTS
%   REL   any value. Anything that is not a Gamma 15/16 result (family
%         'gamma', gammascale 2, analysis 'ic_diff_dynrel_trt' or
%         'ic_diff_dynrel_sserrvar_trt') gives L.applicable false.
%   SEL   [] or a scalar struct with any of CI, obs, nocc, reltype,
%         surface_target (and ngrid, accepted and ignored: the verdict does
%         not depend on it). Any other field gives Development-only with
%         'bad_selection:<field>'.
%   OPTS  [] or a scalar struct:
%         allow_gate   logical, default true. False forbids evaluating the
%                      gate. psyrat_dynrel_summary passes false: the gate
%                      itself calls the summary, so a summary that evaluated
%                      the gate would recurse.
%         label_table  TEST SEAM: a table in the layout of
%                      psyrat_gamma_difftrt_label_table, used instead of it,
%                      so that a test can give an analysis a label without
%                      editing the shipped table.
%         root         TEST SEAM: passed to psyrat_gamma_difftrt_certificate
%                      as the root of the installed code (a copied closure).
%         gate_inputs  the 'gate_inputs' record of THIS REL
%                      (psyrat_gamma_difftrt_certificate), computed earlier
%                      in the caller's session. Only the 'stored_record_check'
%                      service uses it, instead of recomputing the values
%                      digest (unit 9b, round 2: the viewer computes it once
%                      per window). The label form ACCEPTS IT AND IGNORES IT
%                      (second review of 999267d, finding 3): nothing checks
%                      a supplied record against REL, so a record kept from
%                      before a draw changed could let a stored verdict give
%                      a validated label. The label form computes the record
%                      from REL itself, only when a stored verdict would
%                      otherwise be reused or a validated label is bound
%                      (OUTPUT, bound_gate_inputs_digest). A record of
%                      another result must never be passed.
%         gate_fn      TEST SEAM: a function handle called as
%                      [G,timing] = gate_fn(REL,sel) instead of
%                      psyrat_gamma_difftrt_gate, so that a test can count
%                      gate evaluations and script verdicts.
%         Every seam used is listed in L.test_seams. Production code passes
%         none of them. Any other field gives 'bad_option:<name>'.
%
%   OUTPUT, scalar struct L (no NaN outside gate_record, which holds a full
%   gate record when this call evaluated the gate):
%     schema 1 (WHY STILL 1: L is never stored, it is resolved at every
%     view, so no saved file holds an older layout to tell apart; the field
%     gate_inputs_same was ADDED to certificates and no field changed meaning,
%     and every consumer reads fields by name; the third review's m5 is
%     answered by this note, not by a bump); analysis (the result's analysis name or ''); result_analysis
%     (15, 16 or []); applicable; selection (resolved; see DEFAULT
%     SELECTION); table_source ('shipped' or 'test_override'); test_seams;
%     reasons (result-level: 'not_gamma_difftrt', 'bad_option:...',
%     'bad_selection:...', 'label_table_malformed'); certificates (checked,
%     fit_status, fit_digest, fit_reasons, summary_status, summary_digest,
%     summary_reasons, summary_at_fit_digest, summary_changed_since_fit,
%     installed_fit_files_digest, gate_inputs_same: true or false once the
%     reuse precondition was checked, [] otherwise);
%     gate_calls; gate_record (the record this call evaluated, [] if none);
%     bound_gate_inputs_digest (second review of 999267d, findings 4 and 7;
%     the name is kept although it now covers more than the gate inputs:
%     the BINDING DIGEST of REL, local_binding_digest, computed in this call
%     when some analysis shows a validated label: psyrat_canonical_digest of
%     the digest of REL's gate-input record (psyrat_gamma_difftrt_
%     certificate 'gate_inputs') and of the stored qualification and
%     certificate records as they are. '' when no analysis shows a
%     validated label. When it cannot be made (the gate-input record is not
%     complete, or a stored record cannot be serialized), every validated
%     label of the call is DEMOTED to Development-only with the reason
%     'label_binding_unavailable', so that a label that cannot be bound is
%     never shown as validated on any carrier. The service 'label_current'
%     prints a carried validated label only while this digest and the
%     installed summary digest in certificates.summary_digest still hold;
%     ADDED, so schema stays 1 as argued above);
%     errors; and analysis15, analysis16, each with
%       applicable              false for analysis 16 of an analysis-15 result
%       table_label             the table's label ('' when not applicable)
%       label                   '' when no maturity label is assigned; the
%                               resolved value for an explicit table entry
%       status                  'not_assigned', 'validated_label',
%                               'development_only', 'unqualified' or 'not_applicable'
%       text                    the table's text line when the label is
%                               shown, '' otherwise
%       reasons                 machine-readable cellstr
%       numerically_qualified   true, false, or [] (not evaluated)
%       qualification_source    see above
%       stored_default_verdict  the verdict stored at fit time at the default
%                               selection, copied for information ([] when
%                               absent); it is a fact about the fit, not
%                               about the displayed selection
%       mean_not_certified      (unit 10c) the marked means of the verdict
%                               shown: count, count_at_kind (a 1-by-3 cell,
%                               CE, CS, CES, each a number or [] for a kind
%                               the gate did not evaluate: a gate evaluated
%                               at one kind gives [NaN NaN n]) and
%                               n_participant_rows, copied from the stored
%                               qualification when the stored verdict is
%                               reused and from the gate record when the
%                               gate was evaluated; [] otherwise, and [] for
%                               any value that is not known
%       refitted                from the run-time record ([] when absent)
%       outside_region          true, false, or [] (bounds not set, or the
%                               stored design unavailable)
%       region_unchecked        true when the table sets bounds but the
%                               stored design could not be compared with them
%       region_notice           evaluated, outside, unchecked, reason, entries
%                               (one per stratum and quantity outside:
%                               stratum, quantity, value, bounds)
%
%   LEGACY AND DAMAGED RESULTS. A result saved before these records existed
%   (no run-time record, no certificate record, an older schema) is read and
%   resolves to Development-only with the reason; nothing is required of it
%   while the table says Development-only. No field of REL is changed.
%
%   No random number is drawn, nothing is kept between calls, and no file is
%   written.
%
%   See also PSYRAT_GAMMA_DIFFTRT_CERTIFICATE, PSYRAT_GAMMA_DIFFTRT_LABEL_TABLE,
%   PSYRAT_GAMMA_DIFFTRT_GATE, PSYRAT_GAMMA_DIFFTRT_FINALIZE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2
    sel = [];
end
if nargin < 3
    opts = [];
end
if ischar(REL) && strcmp(REL,'stored_record_check')
    %Service call (header): the record checks only; SEL holds the result.
    gi = [];
    if isstruct(opts) && isscalar(opts) && isfield(opts,'gate_inputs')
        gi = opts.gate_inputs;
    end
    L = local_stored_record_check(sel,gi);
    return
end
if ischar(REL) && strcmp(REL,'result_key')
    %Service call (header): the identity of the result SEL (unit 9b).
    L = local_result_key(sel);
    return
end
if ischar(REL) && strcmp(REL,'label_current')
    %Service call (header): may the label SEL be printed for the result
    %OPTS as it is now? (second review of 999267d, findings 4 and 7)
    L = local_label_current(sel,opts);
    return
end
L = local_template();
try
    L = local_resolve(L,REL,sel,opts);
catch err
    L = local_fail_all(local_template(),REL,['resolver_error:' local_id(err)]);
end
end

% =========================================================================
% The resolution
% =========================================================================

function L = local_resolve(L,REL,sel,opts)
%--- options and the result ------------------------------------------------
[O,bad] = local_options(opts);
L.test_seams = O.seams;
[ok,n] = local_result_kind(REL);
if ~ok
    L.reasons = [{'not_gamma_difftrt'} bad];
    return
end
L.analysis = REL.analysis;
L.result_analysis = n;
L.applicable = true;
L.result_key = local_result_key(REL);
L.analysis15.applicable = true;
L.analysis16.applicable = (n == 16);
if n ~= 16
    L.analysis16.status = 'not_applicable';
    L.analysis16.label = '';
end

P = psyrat_gamma_difftrt_policy();
[S,selbad] = local_selection(sel,P,true);
S.surface_target = local_resolved_target(REL,S.surface_target);
L.selection = S;
[T,tsrc,tbad] = local_table(O);
L.table_source = tsrc;
L.reasons = [bad selbad tbad];

%--- cheap facts: the run-time record, the region ---------------------------
Q = local_stored_qualification(REL);
Crec = local_stored_certificate(REL);
names = {'analysis15','analysis16'};
for a = 1:2
    A = L.(names{a});
    if ~A.applicable
        continue
    end
    A.table_label = local_label_of(T,names{a});
    if isstruct(Q)
        A.refitted = local_logical_or_empty(local_get(Q,'refitted',[]));
        A.stored_default_verdict = local_logical_or_empty( ...
            local_get(local_get(Q,names{a},[]),'qualified',[]));
    end
    entry = local_get(T,names{a},[]);
    A.region_notice = local_region(REL,local_get(entry,'region',[]));
    A.outside_region = A.region_notice.outside;
    A.region_unchecked = A.region_notice.unchecked;
    L.(names{a}) = A;
end

%--- a malformed request or table: Development-only, nothing evaluated ------
if ~isempty(L.reasons)
    L = local_all_development_only(L,L.reasons);
    return
end

%--- 1. the table ----------------------------------------------------------
need = false(1,2);
for a = 1:2
    A = L.(names{a});
    if ~A.applicable
        continue
    end
    if isempty(A.table_label)
        A.label = '';
        A.status = 'not_assigned';
        A.reasons = {};
        L.(names{a}) = A;
    elseif strcmp(A.table_label,'development_only')
        A.label = 'development_only';
        A.status = 'development_only';
        A.reasons = {'label_table:development_only'};
        L.(names{a}) = A;
    else
        %Pre-freeze review, C2: an entry above Development-only is honored
        %only when it is complete (its text, every required region bound,
        %and the table's record; label table header, A COMPLETE ENTRY).
        %An incomplete entry is a table that was filled in part, so the
        %result shows Development-only and nothing is hashed for it. The
        %table's label stays in table_label, so the carriers print "Not
        %shown as <label>" with this reason.
        missing = local_entry_missing(T,names{a});
        if isempty(missing) && startsWith(A.region_notice.reason,'region_bound_malformed:')
            A.label = 'development_only';
            A.status = 'development_only';
            A.reasons = {A.region_notice.reason};
            L.(names{a}) = A;
        elseif isempty(missing)
            need(a) = true;
        else
            A.label = 'development_only';
            A.status = 'development_only';
            A.reasons = strcat('label_entry_incomplete:',missing);
            L.(names{a}) = A;
        end
    end
end
if ~any(need)
    return
end

%--- 2a. cheap provenance, from the stored records alone ------------------
%Done before anything is hashed (a result that fails here needs no hash).
fitC = [];
sumfit = [];
if isstruct(Crec)
    fitC = local_get(Crec,'fit',[]);
    sumfit = local_get(Crec,'summary_at_fit',[]);
end
L.certificates.fit_status = local_text(local_get(fitC,'status',''));
L.certificates.fit_digest = local_text(local_get(fitC,'digest',''));
L.certificates.fit_reasons = local_cellstr(local_get(fitC,'reasons',{}));
L.certificates.summary_at_fit_digest = local_text(local_get(sumfit,'digest',''));
cheap = cell(1,2);
for a = find(need)
    cheap{a} = local_cheap_provenance(Q,Crec,fitC,local_get(T,names{a},[]),REL);
end

%--- 2b. the installed code, hashed once, only if some analysis needs it ---
same_summary_as_fit = false;
Cs = [];
if any(cellfun(@isempty,cheap(need)))
    copts = struct();
    if O.has_root
        copts.root = O.root;
    end
    Cs = psyrat_gamma_difftrt_certificate('summary',copts);
    L.certificates.checked = true;
    L.certificates.summary_status = Cs.status;
    L.certificates.summary_digest = Cs.digest;
    L.certificates.summary_reasons = Cs.reasons;
    same_summary_as_fit = strcmp(Cs.status,'complete') && ...
        strcmp(local_text(local_get(sumfit,'status','')),'complete') && ...
        ~isempty(Cs.digest) && strcmp(Cs.digest,L.certificates.summary_at_fit_digest);
    if strcmp(Cs.status,'complete') && ~isempty(L.certificates.summary_at_fit_digest)
        L.certificates.summary_changed_since_fit = ~same_summary_as_fit;
    end
    %READING SWITCH (label table, require_installed_fit_side; default off).
    %Off: a result keeps its fit provenance after a later fit-side edit, as
    %the operative rule of Spec 3.4 reads ("its fit certificate and the
    %installed summary certificate"). On: the installed fit side must also be
    %a validated one, as Ruling 3 can be read ("Any later edit to a closure
    %file returns analyses 15/16 to Development-only until the certificate is
    %re-issued"). Checked against the table's validated_fit_files_digest list
    %(local_installed_provenance).
    if isequal(local_get(T,'require_installed_fit_side',false),true)
        F = psyrat_gamma_difftrt_certificate('fit_files',copts);
        L.certificates.installed_fit_files_digest = F.files_digest;
    end
end

G = [];           %a gate record evaluated by this call, shared by both analyses
gwhy = '';        %why that evaluation gave no record, if it did not
inputs_same = []; %whether the gate's non-draw inputs are as at fit ([] not yet asked)
inputs_why = '';
gi_now = [];      %the gate-input record computed from REL in this call, if any
                  %(reused by the binding for carriers at the end)
for a = find(need)
    an = names{a};
    A = L.(an);
    entry = local_get(T,an,[]);
    why = cheap{a};
    if L.certificates.checked
        %The installed code was hashed in this call (some analysis passed the
        %checks that need no hashing): its reasons are reported for every
        %analysis, also one that already failed a cheap check (header, step 2).
        why = [why local_installed_provenance(Cs,entry,T,L.certificates)]; %#ok<AGROW>
    end

    %The stored fit-time verdict may be reused only under the conditions of
    %step 3(a) of the header (reading 4 for the participant kinds).
    [reuse,reuse_pass_only,reuse_why] = local_reuse(Q,S,P,a,same_summary_as_fit,L.result_analysis);
    %PRECONDITION FOR REUSE (step 3(a)): the gate's non-draw inputs are the
    %ones it read at fit time. Computed once per call, only when a stored
    %verdict would otherwise be reused.
    %Second review of 999267d, finding 3: the record is always computed here
    %from REL, never taken from OPTS.gate_inputs, which nothing checks
    %against REL (a record kept from before a draw changed would otherwise
    %let the stored verdict stand). Reached only when the installed summary
    %code was hashed and equals the code at fit time (local_reuse), so
    %nothing is hashed while the label table says Development-only.
    if reuse
        if isempty(inputs_same)
            [inputs_same,inputs_why,gi_now] = local_same_gate_inputs(Crec,REL,[]);
            L.certificates.gate_inputs_same = inputs_same;
        end
        if ~inputs_same
            reuse = false;
            reuse_pass_only = false;
            reuse_why = inputs_why;
        end
    end

    if ~isempty(why)
        %Provenance failed: no gate verdict is sought. What is known about
        %the numbers is still reported.
        A.label = 'development_only';
        A.status = 'development_only';
        A.reasons = why;
        if reuse && (~reuse_pass_only || isequal(A.stored_default_verdict,true))
            A.numerically_qualified = A.stored_default_verdict;
            A.qualification_source = 'stored_fit_verdict';
        end
        L.(an) = A;
        continue
    end

    %--- 3. the gate at the displayed selection -----------------------------
    verdict = [];
    codes = cell(1,0);
    notes = cell(1,0);
    if ~isempty(reuse_why)
        %Why a stored verdict that exists was not reused (analysis 15 of an
        %analysis-16 result at a subset of the participant kinds).
        notes{end+1} = reuse_why; %#ok<AGROW>
    end
    if reuse
        stored = A.stored_default_verdict;
        if ~isempty(stored) && (stored || ~reuse_pass_only)
            verdict = stored;
            A.qualification_source = 'stored_fit_verdict';
            if ~verdict
                codes = local_cellstr(local_get(local_get(Q,an,[]),'codes',{}));
            end
        end
    end
    if isempty(verdict) && O.allow_gate
        if isempty(G) && isempty(gwhy)
            [G,gwhy] = local_evaluate_gate(REL,S,O);
            L.gate_calls = L.gate_calls + 1;
            L.gate_record = G;
            if ~isempty(gwhy)
                L.errors{end+1} = gwhy;
            end
        end
        if isstruct(G)
            [verdict,codes] = local_gate_verdict(G,a,Q);
            A.qualification_source = 'gate_evaluated';
        else
            %The evaluation was made and gave no record: unavailable, which
            %is never a pass (Spec 3.2, "Unavailable diagnostics fail").
            notes{end+1} = ['gate_unavailable:' gwhy]; %#ok<AGROW>
        end
    end

    A.numerically_qualified = verdict;
    %Unit 10c (owner ruling 1 of 2026-11-20): the marked-means record of the
    %verdict shown, copied into the label so that every carrier of the label
    %reads one count: the stored record's when the stored verdict is reused,
    %the evaluated record's when the gate was evaluated here; [] otherwise.
    A.mean_not_certified = [];
    if strcmp(A.qualification_source,'stored_fit_verdict')
        A.mean_not_certified = local_marks_of(local_get(local_get(Q,an,[]), ...
            'mean_not_certified',[]));
    elseif strcmp(A.qualification_source,'gate_evaluated') && isstruct(G)
        A.mean_not_certified = local_marks_of(local_get(local_get(G,an,[]), ...
            'mean_not_certified',[]));
    end
    if isempty(verdict)
        A.label = 'development_only';
        A.status = 'development_only';
        A.reasons = [{'gate_not_evaluated_for_selection'} notes];
    elseif verdict
        A.label = A.table_label;
        A.status = 'validated_label';
        A.text = local_text(local_get(entry,'text',''));
        A.reasons = notes;
    else
        A.label = 'development_only';
        A.status = 'unqualified';
        A.reasons = [{'gate_not_passed_for_selection'} codes notes];
    end
    L.(an) = A;
end

%--- binding for carriers (second review of 999267d, findings 4 and 7) ------
%A carrier may print this label later, for a result it recognizes by
%L.result_key, which tells results apart by their b draws only. A label that
%shows a validated label therefore records the BINDING DIGEST of REL as it
%was when the label was resolved (L.bound_gate_inputs_digest;
%local_binding_digest: the gate-input record and the stored qualification
%and certificate records), beside the installed summary digest it was
%resolved with (L.certificates.summary_digest, always set when a validated
%label is possible, step 2b). The service 'label_current' lets a carrier
%print the label only while both still hold. The gate-input record computed
%above for reuse is used when there is one, so a call that reused a stored
%verdict hashes the gate inputs once; a verdict from an evaluated gate
%computes it here, once. A label in which no analysis shows a validated
%label claims nothing a later change could make false: nothing is hashed.
%A LABEL THAT CANNOT BE BOUND IS NOT SHOWN AS VALIDATED (the independent
%review of the fix, M1(b)): when the binding digest cannot be made (the
%gate-input record is not complete, through an unserializable field or a
%failed hash, or a stored record cannot be serialized), every validated
%label of this call becomes Development-only with the reason
%'label_binding_unavailable'. Otherwise the screen, the figure and the
%estimand lines would show a label that every carrier asking
%'label_current' withholds. The verdict itself (numerically_qualified, its
%source and marks) is kept: it is a fact about the numbers, not a label.
if strcmp(L.analysis15.status,'validated_label') || strcmp(L.analysis16.status,'validated_label')
    if ~(isstruct(gi_now) && isscalar(gi_now))
        try
            gi_now = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
        catch
            gi_now = [];
        end
    end
    L.bound_gate_inputs_digest = local_binding_digest(REL,gi_now);
    if isempty(L.bound_gate_inputs_digest)
        for a = 1:2
            A = L.(names{a});
            if strcmp(A.status,'validated_label')
                A.label = 'development_only';
                A.status = 'development_only';
                A.text = '';
                A.reasons = [{'label_binding_unavailable'} reshape(A.reasons,1,[])];
                L.(names{a}) = A;
            end
        end
    end
end
end

function d = local_binding_digest(REL,gi)
%The BINDING DIGEST of REL (header, OUTPUT, bound_gate_inputs_digest; the
%service 'label_current'): psyrat_canonical_digest of a struct holding
%  gate_inputs    the digest of GI, REL's 'gate_inputs' record
%                 (psyrat_gamma_difftrt_certificate), which must be
%                 complete: the non-draw inputs of the gate and the values
%                 of every per-draw field it reads;
%  qualification  the stored run-time record out.conv.
%                 gamma_difftrt_qualification as it is (the verdict a reused
%                 label rests on);
%  certificate    the stored certificate record out.gamma_difftrt_certificate
%                 as it is (fit status and digest, summary at fit, the
%                 stored gate-input record).
%An absent record enters as a marker, so that removing it changes the
%digest. As written (psyrat_gamma_difftrt_finalize, local_empty_
%qualification and local_qualification; psyrat_gamma_difftrt_certificate,
%local_record and the records it nests), both hold only structs, cells,
%char, logical and numeric values, which psyrat_canonical_digest
%serializes exactly (read from its header, 2026-11-25); a value of another
%class (a hand-edited record) makes it throw, and the result is then ''
%(no binding, fails closed). Not
%covered: the refit history (out.conv.gamma_difftrt_refit), which no label
%reads, and the label table, which the carrier does not re-read (a table
%change reaches a carrier through a new resolution). '' when GI is not
%complete or anything fails. Never throws.
d = '';
try
    if ~(isstruct(gi) && isscalar(gi) && ...
            strcmp(local_text(local_get(gi,'status','')),'complete') && ...
            ~isempty(local_text(local_get(gi,'digest',''))))
        return
    end
    absent = struct('psyrat_absent_record',true);
    out = local_get(REL,'out',[]);
    q = local_get(local_get(out,'conv',[]),'gamma_difftrt_qualification',absent);
    c = local_get(out,'gamma_difftrt_certificate',absent);
    d = psyrat_canonical_digest(struct('gate_inputs',local_text(gi.digest), ...
        'qualification',{q},'certificate',{c}));
    if ~ischar(d)
        d = '';
    end
catch
    d = '';
end
end

function tf = local_label_current(L,REL)
%Service 'label_current' (header). Never throws.
tf = false;
try
    if ~(isstruct(L) && isscalar(L))
        return
    end
    shows = false;
    islabel = false;   %true once one analysis entry with a status is seen
    for a = {'analysis15','analysis16'}
        if isfield(L,a{1})
            A = L.(a{1});
            if isstruct(A) && isscalar(A) && isfield(A,'status') && ischar(A.status)
                islabel = true;
                if strcmp(A.status,'validated_label')
                    shows = true;
                end
            end
        end
    end
    if ~islabel
        %A struct that holds no analysis entry with a status is not a label
        %(header: anything that is not a label gives false). Without this a
        %struct of another kind would be answered like a label that claims
        %nothing, with true.
        return
    end
    if ~shows
        tf = true;   %a label that claims nothing; nothing is hashed
        return
    end
    %the two digests and the key the label was resolved with
    if ~(isfield(L,'result_key') && isfield(L,'bound_gate_inputs_digest') && ...
            isfield(L,'certificates') && isstruct(L.certificates) && ...
            isscalar(L.certificates) && isfield(L.certificates,'summary_digest') && ...
            isfield(L.certificates,'installed_fit_files_digest'))
        return
    end
    key = L.result_key;
    bound = L.bound_gate_inputs_digest;
    was = L.certificates.summary_digest;
    if ~(ischar(key) && ~isempty(key) && ischar(bound) && ~isempty(bound) && ...
            ischar(was) && ~isempty(was))
        return
    end
    %(1) the same result
    if ~strcmp(local_result_key(REL),key)
        return
    end
    %(2) the installed summary code, hashed as step 2b hashes it (no seam)
    Cs = psyrat_gamma_difftrt_certificate('summary');
    if ~(strcmp(local_text(local_get(Cs,'status','')),'complete') && ...
            strcmp(local_text(local_get(Cs,'digest','')),was))
        return
    end
    %(3) the binding digest of REL as it is now
    G = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
    now_digest = local_binding_digest(REL,G);
    tf = ~isempty(now_digest) && strcmp(now_digest,bound);
    %(4) Pre-freeze review, A1: the INSTALLED FIT SIDE, for a label resolved
    %under the reading switch. Step 2b records the installed fit-side files
    %digest in L.certificates.installed_fit_files_digest exactly when the
    %table's require_installed_fit_side is true, and a validated label under
    %the switch implies that digest was complete and listed by the table
    %(local_installed_provenance). Such a label is current only while the
    %fit side hashes to the same digest now (Ruling 3: a closure edit
    %returns the analyses to Development-only "until the certificate is
    %re-issued"). A label resolved with the switch off carries '' and is
    %not checked here, as the full resolver does not check it either. A
    %field that is not text gives false (it cannot be compared).
    if tf
        fitwas = L.certificates.installed_fit_files_digest;
        if ~ischar(fitwas)
            tf = false;
        elseif ~isempty(fitwas)
            F = psyrat_gamma_difftrt_certificate('fit_files');
            tf = strcmp(local_text(local_get(F,'status','')),'complete') && ...
                strcmp(local_text(local_get(F,'files_digest','')),fitwas);
        end
    end
catch
    tf = false;
end
tf = logical(tf);
end

function M = local_marks_of(m)
%Unit 10c: count, count_at_kind (1 by 3: CE, CS, CES) and n_participant_rows
%of a mean_not_certified record of the gate (or of the stored qualification,
%which keeps count, count_at_kind and the names). n_participant_rows is
%counted from the names ('participant.' after an optional 'stratum <s>: ')
%when the record holds no such field. A value that is not known is [] (L
%holds no NaN outside gate_record; header, OUTPUT). [] when M is not
%readable.
M = [];
if ~(isstruct(m) && isscalar(m) && isfield(m,'count'))
    return
end
M = struct('count',[],'count_at_kind',[],'n_participant_rows',[]);
k = local_num(local_get(m,'count',[]));
if ~isempty(k) && isfinite(k)
    M.count = k;
end
%Unit 10c round 4 (Major 1): each kind on its own. A gate evaluated at one
%coefficient kind leaves the other two NaN, "not evaluated"; keeping the
%triple only when all three were finite dropped the count of the kind that
%was evaluated. A 1-by-3 cell, [] for a kind not known, keeps L free of NaN.
c = local_get(m,'count_at_kind',[]);
if isnumeric(c) && numel(c) == 3
    M.count_at_kind = cell(1,3);
    for j = 1:3
        if isfinite(c(j))
            M.count_at_kind{j} = double(c(j));
        end
    end
end
n = local_num(local_get(m,'n_participant_rows',[]));
if ~isempty(n) && isfinite(n)
    M.n_participant_rows = n;
else
    q = local_cellstr(local_get(m,'quantities',{}));
    M.n_participant_rows = nnz(~cellfun(@isempty,regexp(q,'^(stratum [^:]*: )?participant\.','once')));
end
end

function why = local_cheap_provenance(Q,Crec,fitC,entry,REL)
%Provenance reasons that need no hashing: the stored records, the stored fit
%digest against the table, the run-time preclusions, a certificate made
%through a test seam, and the binding of the certificate to the b draws.
why = cell(1,0);
if ~isstruct(Q)
    why{end+1} = 'qualification_record_missing';
end
if isempty(Crec)
    why{end+1} = 'fit_certificate_missing';
elseif ~isstruct(Crec)
    why{end+1} = 'fit_certificate_schema_unsupported';
elseif ~(isstruct(fitC) && isscalar(fitC))
    why{end+1} = 'fit_certificate_missing';
elseif ~strcmp(local_text(local_get(fitC,'status','')),'complete')
    why{end+1} = 'fit_certificate_unavailable';
else
    if ~strcmp(local_text(local_get(fitC,'root_source','')),'installed')
        %A certificate made from a copied tree (the certificate's test
        %seam) never certifies a result.
        why{end+1} = 'fit_certificate_test_override';
    end
    validated = local_digest_list(local_get(entry,'validated_fit_digest',''));
    if isempty(validated)
        why{end+1} = 'label_table_fit_digest_missing';
    elseif ~any(strcmp(local_text(local_get(fitC,'digest','')),validated))
        why{end+1} = 'fit_certificate_not_validated';
    end
    if ~local_draws_bound(fitC,REL)
        why{end+1} = 'fit_certificate_not_bound_to_these_draws';
    end
end
if isstruct(Q)
    precluded = local_cellstr(local_get(Q,'label_precluded_by',{}));
    for k = 1:numel(precluded)
        why{end+1} = ['label_precluded:' precluded{k}]; %#ok<AGROW>
    end
    if isempty(precluded) && ~isequal(local_get(Q,'label_preconditions_met',false),true)
        why{end+1} = 'label_preconditions_not_met';
    end
end
end

function why = local_installed_provenance(Cs,entry,T,C)
%Provenance reasons about the INSTALLED code (after hashing).
why = cell(1,0);
if ~(isstruct(Cs) && strcmp(Cs.status,'complete'))
    why{end+1} = 'summary_certificate_unavailable';
else
    validated = local_digest_list(local_get(entry,'validated_summary_digest',''));
    if isempty(validated)
        why{end+1} = 'label_table_summary_digest_missing';
    elseif ~any(strcmp(Cs.digest,validated))
        why{end+1} = 'summary_certificate_not_validated';
    end
end
if isequal(local_get(T,'require_installed_fit_side',false),true)
    %READING SWITCH on (header): the installed fit side's files must be one
    %of the VALIDATED fit-file digests the table lists, never compared with
    %the result's own stored files (so that a re-issue listed in the table
    %restores the label of results fitted before the edit).
    installed = local_text(local_get(C,'installed_fit_files_digest',''));
    validated = local_digest_list(local_get(entry,'validated_fit_files_digest',''));
    if isempty(validated)
        why{end+1} = 'label_table_fit_files_digest_missing';
    elseif isempty(installed) || ~any(strcmp(installed,validated))
        why{end+1} = 'installed_fit_side_not_validated';
    end
end
end

function tf = local_draws_bound(fitC,REL)
%The fingerprint of each stratum's stored b draws equals the one the fit
%certificate recorded (psyrat_gamma_difftrt_chainorder computes it, the same
%implementation the capture used).
tf = false;
try
    I = local_get(fitC,'items',[]);
    fps = local_get(I,'draws_fingerprint',{});
    ns = numel(REL.out.labels);
    if ~iscell(fps) || numel(fps) ~= ns
        return
    end
    for s = 1:ns
        binding = struct('stratum',s);
        binding.order_source = REL.out.b{s};
        [~,~,~,fp] = psyrat_gamma_difftrt_chainorder([],[],binding);
        if isempty(fp) || ~isequal(fp,fps{s})
            return
        end
    end
    tf = true;
catch
    tf = false;
end
end

function k = local_result_key(REL)
%The identity of a result (header, 'result_key'): the analysis name and the
%stored per-stratum b fingerprints, digested together. '' when any stratum
%has no readable fingerprint. Never throws.
k = '';
try
    di = REL.out.draw_index;
    if ~iscell(di) || isempty(di) || ~ischar(REL.analysis)
        return
    end
    fp = cell(1,numel(di));
    for s = 1:numel(di)
        f = local_get(di{s},'fingerprint',[]);
        if ~(isnumeric(f) && numel(f) == 4 && all(isfinite(f)))
            return
        end
        fp{s} = double(reshape(f,1,[]));
    end
    k = psyrat_canonical_digest(struct('analysis',REL.analysis,'fingerprints',{fp}));
catch
    k = '';
end
end

function C = local_stored_record_check(REL,gi)
%Service call 'stored_record_check' (header): the checks of step 3(a) that
%concern the stored record, with the functions step 3(a) uses, the summary
%comparison exactly as step 2b computes same_summary_as_fit, and the
%stored-selection test of local_reuse.
C = struct('schema',1,'applicable',false,'record_present',false, ...
    'certificate_present',false,'draws_bound',[],'summary_same_as_fit',[], ...
    'gate_inputs_same',[],'stored_selection_default',[],'belongs',false, ...
    'reasons',{cell(1,0)},'summary_digest','');
try
    if ~local_result_kind(REL)
        C.reasons = {'not_gamma_difftrt'};
        return
    end
    C.applicable = true;
    Q = local_stored_qualification(REL);
    C.record_present = isstruct(Q);
    if ~C.record_present
        C.reasons{end+1} = 'qualification_record_missing';
    else
        %The stored verdict was computed at the default selection, as
        %local_reuse requires before it reuses it (same expressions).
        QS = local_get(Q,'selection',[]);
        if ~(isstruct(QS) && isscalar(QS))
            C.stored_selection_default = false;
            C.reasons{end+1} = 'stored_verdict_selection_unrecorded';
        else
            P = psyrat_gamma_difftrt_policy();
            [stored,bad] = local_selection(QS,P,false);
            %The gate takes the coefficient kinds as "a scalar or a vector of
            %distinct values" (psyrat_gamma_difftrt_gate, INPUTS, SEL.reltype);
            %local_selection sorts and makes them unique, so a repeated kind
            %([1 2 3 3]) is checked here, before that normalization can hide
            %it, and counts as malformed.
            rt = local_get(QS,'reltype',[]);
            if ~isempty(rt) && isnumeric(rt) && numel(unique(rt(:))) ~= numel(rt)
                bad{end+1} = 'bad_selection:reltype_repeated';
            end
            if isempty(stored.surface_target)
                stored.surface_target = 'population_marginal';
            end
            %the driving analysis: 2 (analysis 16, participant kinds checked)
            %for an analysis-16 result, 1 otherwise
            [~,n] = local_result_kind(REL);
            a = 1 + isequal(n,16);
            if ~isempty(bad)
                %a malformed field was replaced by its default above; it is
                %not evidence of the default selection
                C.stored_selection_default = false;
                C.reasons{end+1} = 'stored_verdict_selection_malformed';
            else
                C.stored_selection_default = local_is_default(stored,P,a);
                if ~C.stored_selection_default
                    C.reasons{end+1} = 'stored_verdict_not_default_selection';
                end
            end
        end
    end
    Crec = local_stored_certificate(REL);
    if isempty(Crec)
        C.reasons{end+1} = 'fit_certificate_missing';
    elseif ~isstruct(Crec)
        C.reasons{end+1} = 'fit_certificate_schema_unsupported';
    else
        C.certificate_present = true;
        C.draws_bound = local_draws_bound(local_get(Crec,'fit',[]),REL);
        if ~C.draws_bound
            C.reasons{end+1} = 'fit_certificate_not_bound_to_these_draws';
        end
        sumfit = local_get(Crec,'summary_at_fit',[]);
        fitdigest = local_text(local_get(sumfit,'digest',''));
        Cs = psyrat_gamma_difftrt_certificate('summary');
        %the installed summary digest this check was made under ('' when
        %unavailable), so that a display can tell whether the installed code
        %changed since (review of f807153, minor 6)
        C.summary_digest = Cs.digest;
        C.summary_same_as_fit = strcmp(Cs.status,'complete') && ...
            strcmp(local_text(local_get(sumfit,'status','')),'complete') && ...
            ~isempty(Cs.digest) && strcmp(Cs.digest,fitdigest);
        if ~strcmp(Cs.status,'complete')
            C.reasons{end+1} = 'summary_certificate_unavailable';
        elseif ~strcmp(local_text(local_get(sumfit,'status','')),'complete') || isempty(fitdigest)
            C.reasons{end+1} = 'summary_at_fit_unavailable';
        elseif ~C.summary_same_as_fit
            C.reasons{end+1} = 'summary_changed_since_fit';
        end
        [C.gate_inputs_same,why] = local_same_gate_inputs(Crec,REL,gi);
        if ~C.gate_inputs_same
            C.reasons{end+1} = why;
        end
    end
    C.belongs = C.record_present && isequal(C.draws_bound,true) && ...
        isequal(C.summary_same_as_fit,true) && isequal(C.gate_inputs_same,true) && ...
        isequal(C.stored_selection_default,true);
catch err
    C.belongs = false;
    C.reasons{end+1} = ['stored_record_check_error:' local_id(err)];
end
end

function [same,why,cur] = local_same_gate_inputs(Crec,REL,cur)
%True when the digest of the gate's non-draw inputs computed now equals the
%one finalize stored with the certificate record (header, step 3(a)). CUR,
%when given, is the 'gate_inputs' record of this same REL computed earlier
%in the caller's session (option gate_inputs; unit 9b, round 2: the viewer
%computes it once per window, because a result cannot change while it is
%displayed); otherwise it is computed here. Only the 'stored_record_check'
%service passes a CUR; the label form always passes [] (second review of
%999267d, finding 3). The record used is returned as CUR (unchanged when the
%stored record lacks a digest and nothing was computed), so that the label
%form can bind its label to it (findings 4 and 7).
%SCHEMA (unit 9b, round 2): the record's definition changed with unit 9b
%(values of the per-draw fields, schema 2). A record stored under another
%schema is NOT reported as changed: 'stored_verdict_gate_inputs_earlier_
%definition', and the verdict is not reused (fails closed, honestly named).
same = false;
why = '';
stored = local_get(Crec,'gate_inputs',[]);
if ~(isstruct(stored) && isscalar(stored) && strcmp(local_text(local_get(stored,'status','')), ...
        'complete') && ~isempty(local_text(local_get(stored,'digest',''))))
    why = 'stored_verdict_gate_inputs_unrecorded';
    return
end
if nargin < 3 || ~(isstruct(cur) && isscalar(cur) && isfield(cur,'status'))
    try
        cur = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
    catch
        cur = struct('status','unavailable','digest','','schema',[]);
    end
end
%The record computed NOW is checked first (unit 9b, round 4): a digest that
%could not be computed (the certificate failed; its fallback has no schema)
%is unreadable, never an earlier definition.
if ~strcmp(local_text(local_get(cur,'status','')),'complete')
    why = 'stored_verdict_gate_inputs_unreadable';
elseif ~isequal(local_get(stored,'schema',[]),local_get(cur,'schema',[]))
    why = 'stored_verdict_gate_inputs_earlier_definition';
elseif ~strcmp(local_text(local_get(cur,'digest','')),stored.digest)
    why = 'stored_verdict_gate_inputs_changed';
else
    same = true;
end
end

function [reuse,pass_only,why] = local_reuse(Q,S,P,a,same_summary_as_fit,n)
%May the verdict stored at fit time stand for the displayed selection?
%Requires the run-time record, the same summary code at view as at fit
%(installed digest equals summary_at_fit), and, apart from the participant
%kinds, the default selection on both sides (local_is_default). N is the
%result's analysis (15 or 16). WHY is '' or the reason a stored verdict was
%not reused although the rest of the selection was the default.
%PARTICIPANT KINDS (analysis 16; reading 4, a reading of the orchestrating
%session of 2026-11-20, to be confirmed by the maintainer). The stored
%verdict was computed for the kinds of its own selection (the default: all
%three). A displayed SUBSET of those kinds is covered by a stored PASS: the
%gate is a conjunction (psyrat_gamma_difftrt_gate.m, local_analysis: passed
%only if every row of the set passed and no reason is recorded), the rows
%of a single kind are exactly those of the same kind in the three-kind call
%(each kind's participant rows come from a seam call with that kind; the
%surface rows of all three kinds and the variance table do not depend on
%the selected kind, which the seam checks: varcomp_depends_on_reltype), and
%every row is judged by the same per-row criteria from the policy. A stored
%FAIL is reused only for the very same set of kinds, because failing rows of
%another kind say nothing about the displayed one. PASS_ONLY is true when
%only a stored pass may be reused.
%ANALYSIS 15 OF AN ANALYSIS-16 RESULT AT A SUBSET OF THE KINDS. The gate run
%at that subset takes its common rows from the participant-table seam call
%of the first displayed kind, and under the gate's "ONE LIMIT"
%(psyrat_gamma_difftrt_gate.m) a failure of that call fails analysis 15 as
%well. A stored analysis-15 pass at all three kinds therefore says what the
%gate would return at the subset only when every kind's seam call was clean,
%which a stored analysis-16 PASS establishes (an empty reasons16 at all three
%kinds). So the stored analysis-15 verdict is reused at a subset only when
%the stored analysis-16 verdict passed; otherwise it is not reused
%('analysis15_stored_verdict_needs_stored_analysis16_pass'), and the gate is
%evaluated or, when that is not allowed, the verdict is unknown. An
%analysis-15 result has no participant table, so its stored verdict stands
%for any participant kinds.
reuse = false;
pass_only = false;
why = '';
if ~(isstruct(Q) && same_summary_as_fit)
    return
end
QS = local_get(Q,'selection',[]);
if ~(isstruct(QS) && isscalar(QS))
    return
end
stored = local_selection(QS,P,false);
if isempty(stored.surface_target)
    %The fit-time gate is called with the policy default, and the stamp of
    %a fresh fit names the population-marginal surface.
    stored.surface_target = 'population_marginal';
end
if ~(local_is_default(S,P,1) && local_is_default(stored,P,1))
    return
end
if a == 1
    if ~isequal(n,16) || isequal(S.reltype,stored.reltype)
        reuse = true;
    elseif all(ismember(S.reltype,stored.reltype)) && ...
            isequal(local_get(local_get(Q,'analysis16',[]),'qualified',[]),true)
        reuse = true;
    else
        why = 'analysis15_stored_verdict_needs_stored_analysis16_pass';
    end
    return
end
if isequal(S.reltype,stored.reltype)
    reuse = true;
elseif all(ismember(S.reltype,stored.reltype))
    reuse = true;
    pass_only = true;
end
end

% =========================================================================
% The gate
% =========================================================================

function [G,why] = local_evaluate_gate(REL,S,O)
%One evaluation at the displayed selection, with ngrid = 2 (see header).
why = '';
gsel = struct('CI',S.CI,'obs',S.obs,'nocc',S.nocc,'reltype',S.reltype,'ngrid',2);
if ~isempty(S.surface_target)
    gsel.surface_target = S.surface_target;
end
try
    if O.has_gate_fn
        G = O.gate_fn(REL,gsel);
    else
        G = psyrat_gamma_difftrt_gate(REL,gsel);
    end
    if ~(isstruct(G) && isscalar(G))
        G = [];
        why = 'gate_returned_no_record';
    end
catch err
    G = [];
    why = ['gate_error:' local_id(err)];
end
end

function [verdict,codes] = local_gate_verdict(G,a,Q)
%Numerically qualified for analysis a, as the run-time record defines it.
names = {'analysis15','analysis16'};
codes = cell(1,0);
g = local_get(G,names{a},[]);
pass = isequal(local_get(g,'applicable',false),true) && ...
    isequal(local_get(g,'passed',false),true) && ...
    isequal(local_get(g,'evaluable',false),true);
if a == 2
    g15 = local_get(G,'analysis15',[]);
    pass15 = isequal(local_get(g15,'passed',false),true) && ...
        isequal(local_get(g15,'evaluable',false),true);
    if pass && ~pass15
        codes{end+1} = 'analysis15_gate_not_passed';
    end
    pass = pass && pass15;
end
early = isequal(local_get(Q,'early_check_passed',false),true);
if ~early
    codes{end+1} = 'early_check_failed';
end
%Pre-freeze review, A3. Two conditions of the stored run-time record that do
%not depend on the selection: the final fit was not categorized as passed
%by postfit (finalize adds 'final_fit_category_not_passed' to the codes of
%the DRIVING analysis only, for example after a postfit error on a passing
%gate), and an error was recorded while finalize built the record (Q.errors;
%finalize then marks both analyses unqualified, psyrat_gamma_difftrt_
%finalize, local_force_unqualified). The provenance checks do not exclude
%them: the first never enters label_precluded_by, and of the finalize
%errors only those of the qualification step itself leave
%label_preconditions_met false or a preclusion behind (an error in the
%step that reads the gate record or the refit history, for example, does
%not; psyrat_gamma_difftrt_finalize.m, 258-271). Without these lines
%a result stored as unqualified for either reason could show a validated
%label at a selection whose gate is evaluated here. A result whose run
%record says it is not qualified for a reason that holds at every
%selection is not qualified at this one either.
%Finalize writes both containers even on a healthy fit. A missing or
%malformed container cannot establish that the original run was eligible.
savedCodes = local_get(local_get(Q,names{a},[]),'codes',[]);
codesReadable = iscellstr(savedCodes);
recorded = local_cellstr(savedCodes);
category_ok = ~any(strcmp(recorded,'final_fit_category_not_passed'));
if ~category_ok
    codes{end+1} = 'final_fit_category_not_passed';
end
errs = local_get(Q,'errors',[]);
finalize_ok = codesReadable && iscell(errs) && isempty(errs) && ...
    ~any(strcmp(recorded,'finalize_error'));
if ~finalize_ok
    codes{end+1} = 'finalize_error';
end
if ~pass
    codes = [local_cellstr(local_get(g,'codes',{})) codes];
end
verdict = pass && early && category_ok && finalize_ok;
end

% =========================================================================
% Selections
% =========================================================================

function [S,bad] = local_selection(sel,P,strict)
%The selection with the policy's defaults filled in. STRICT refuses a field
%outside the list (a displayed selection); otherwise unknown fields (such as
%the gate's own) are ignored.
bad = cell(1,0);
S = struct('CI',P.default_selection.CI,'obs',[],'nocc',[], ...
    'reltype',reshape(P.participant_table.reltype,1,[]),'surface_target','');
if isempty(sel)
    return
end
if ~(isstruct(sel) && isscalar(sel))
    bad{end+1} = 'bad_selection:not_a_struct';
    return
end
known = {'CI','obs','nocc','reltype','surface_target','ngrid'};
names = fieldnames(sel);
for k = 1:numel(names)
    f = names{k};
    v = sel.(f);
    if ~ismember(f,known)
        if strict
            bad{end+1} = ['bad_selection:' f]; %#ok<AGROW>
        end
        continue
    end
    switch f
        case 'CI'
            if isempty(v)
                continue
            end
            if isnumeric(v) && isscalar(v) && isreal(v) && v > 0 && v <= 1
                S.CI = double(v);
            else
                bad{end+1} = 'bad_selection:CI'; %#ok<AGROW>
            end
        case 'obs'
            if isempty(v) || (isnumeric(v) && isreal(v))
                S.obs = double(v);
            else
                bad{end+1} = 'bad_selection:obs'; %#ok<AGROW>
            end
        case 'nocc'
            if isempty(v)
                S.nocc = [];
            elseif isnumeric(v) && isscalar(v) && isreal(v)
                S.nocc = double(v);
            elseif (ischar(v) || (isstring(v) && isscalar(v))) && strcmpi(char(v),'observed')
                S.nocc = 'observed';
            else
                bad{end+1} = 'bad_selection:nocc'; %#ok<AGROW>
            end
        case 'reltype'
            if isempty(v)
                continue
            end
            if isnumeric(v) && isreal(v) && all(ismember(v(:),[1 2 3]))
                S.reltype = reshape(unique(double(v(:))),1,[]);
            else
                bad{end+1} = 'bad_selection:reltype'; %#ok<AGROW>
            end
        case 'surface_target'
            if isempty(v)
                S.surface_target = '';
            elseif ischar(v) || (isstring(v) && isscalar(v))
                S.surface_target = char(v);
            else
                bad{end+1} = 'bad_selection:surface_target'; %#ok<AGROW>
            end
        otherwise
            %ngrid: accepted and ignored (header)
    end
end
end

function t = local_resolved_target(REL,t)
%An empty surface target means the stored stamp's target, as the summary
%resolves it (psyrat_gamma_difftrt_target: explicit, else valid stored, else
%population-marginal).
if ~isempty(t)
    return
end
t = 'population_marginal';
try
    stamp = REL.out.gamma_difftrt_target;
    if isstruct(stamp) && isscalar(stamp) && isfield(stamp,'surface_target') && ...
            any(strcmp(stamp.surface_target,{'population_marginal','typical_person'}))
        t = stamp.surface_target;
    end
catch
    t = 'population_marginal';
end
end

function tf = local_is_default(S,P,a)
%The policy's default selection (header, DEFAULT SELECTION). For analysis
%16 (a == 2) the participant kinds must be all three.
tf = isequal(S.CI,P.default_selection.CI) && isempty(S.obs) && ...
    (isempty(S.nocc) || isequal(S.nocc,1)) && ...
    strcmp(S.surface_target,'population_marginal');
if a == 2
    tf = tf && isequal(S.reltype,reshape(P.participant_table.reltype,1,[]));
end
end

% =========================================================================
% The tested region
% =========================================================================

function N = local_region(REL,bounds)
%Compare the stored design of every fitted stratum with the table's bounds.
N = struct('evaluated',false,'outside',[],'unchecked',false,'reason','','entries', ...
    struct('stratum',{},'quantity',{},'value',{},'bounds',{}));
%UNCHECKED is true when the table sets bounds but the result's stored design
%cannot be compared with them (a design record missing, unavailable or
%malformed). The label is not withheld for that, but the carriers print a
%distinct "tested region could not be checked" notice: nothing is kept
%silently.
names = {'participants','occasions','moderators','trials_per_cell', ...
    'missing_cell_share','scores','strata'};
if ~(isstruct(bounds) && isscalar(bounds))
    N.reason = 'region_bounds_unreadable';
    N.unchecked = true;
    return
end
set = {};
for k = 1:numel(names)
    if isfield(bounds,names{k}) && ~isempty(bounds.(names{k}))
        b = bounds.(names{k});
        valid = isnumeric(b) && isreal(b) && isvector(b) && numel(b) == 2 && ...
            all(isfinite(b)) && b(1) <= b(2);
        %Ruling 4 of 2026-11-20 fixes the validation to complete grids.
        if ~valid || (strcmp(names{k},'missing_cell_share') && any(b ~= 0))
            N.reason = ['region_bound_malformed:' names{k}];
            N.unchecked = true;
            return
        end
        set{end+1} = names{k}; %#ok<AGROW>
    end
end
if isempty(set)
    N.reason = 'region_bounds_not_set';
    return
end
[D,why] = local_design(REL);
if ~isempty(why)
    N.reason = why;
    N.unchecked = true;
    return
end
for s = 1:numel(D)
    for k = 1:numel(set)
        q = set{k};
        v = D(s).(q);
        if isempty(v) || any(~isfinite(v))
            N.reason = sprintf('design_unavailable:%s:stratum%d',q,s);
            N.entries = N.entries([]);
            N.unchecked = true;
            return
        end
        b = double(bounds.(q));
        if any(v < b(1) | v > b(2))
            N.entries(end+1) = struct('stratum',s,'quantity',q,'value',v, ...
                'bounds',reshape(b,1,2));
        end
    end
end
N.evaluated = true;
N.outside = ~isempty(N.entries);
end

function [D,why] = local_design(REL)
%The design values of Spec 9 for each fitted stratum, from what the result
%stores: out.gamma_difftrt_design{s} (NSUB, NOCC, NOBS, NOID, from the Stan
%data, written by psyrat_gamma_difftrt_capture), REL.ndim, and
%out.ntrials_ev(:,s) (each event's median trials per occupied cell).
D = struct('participants',{},'occasions',{},'moderators',{},'trials_per_cell',{}, ...
    'missing_cell_share',{},'scores',{},'strata',{});
why = '';
out = local_get(REL,'out',[]);
labels = local_get(out,'labels',[]);
design = local_get(out,'gamma_difftrt_design',[]);
if ~iscell(labels) || isempty(labels)
    why = 'design_unavailable:strata';
    return
end
ns = numel(labels);
if ~iscell(design) || numel(design) < ns
    why = 'design_unavailable:gamma_difftrt_design';
    return
end
nev = local_get(out,'ntrials_ev',[]);
ndim = local_num(local_get(REL,'ndim',[]));
for s = 1:ns
    d = design{s};
    if ~isequal(local_get(d,'available',false),true)
        why = sprintf('design_unavailable:gamma_difftrt_design:stratum%d',s);
        D = D([]);
        return
    end
    nsub = local_num(local_get(d,'NSUB',[]));
    nocc = local_num(local_get(d,'NOCC',[]));
    noid = local_num(local_get(d,'NOID',[]));
    tr = [];
    if isnumeric(nev) && size(nev,2) >= s
        tr = double(reshape(nev(:,s),1,[]));
    end
    share = [];
    if ~isempty(nsub) && ~isempty(nocc) && ~isempty(noid) && nsub > 0 && nocc > 0
        share = 1 - noid / (nsub * nocc);
    end
    D(s) = struct('participants',nsub,'occasions',nocc,'moderators',ndim, ...
        'trials_per_cell',tr,'missing_cell_share',share, ...
        'scores',local_num(local_get(d,'NOBS',[])),'strata',ns);
end
end

% =========================================================================
% Inputs
% =========================================================================

function [O,bad] = local_options(opts)
O = struct('allow_gate',true,'has_table',false,'label_table',[], ...
    'has_root',false,'root','', ...
    'has_gate_fn',false,'gate_fn',[],'seams',{cell(1,0)},'gate_inputs',[]);
bad = cell(1,0);
if isempty(opts)
    return
end
if ~(isstruct(opts) && isscalar(opts))
    bad{end+1} = 'bad_option:not_a_struct';
    return
end
names = fieldnames(opts);
for k = 1:numel(names)
    v = opts.(names{k});
    switch names{k}
        case 'allow_gate'
            if (islogical(v) || isnumeric(v)) && isscalar(v) && ~isnan(double(v))
                O.allow_gate = logical(v);
            else
                bad{end+1} = 'bad_option:allow_gate'; %#ok<AGROW>
            end
        case 'label_table'
            O.has_table = true;
            O.label_table = v;
            O.seams{end+1} = 'label_table';
        case 'root'
            O.has_root = true;
            O.root = v;
            O.seams{end+1} = 'root';
        case 'gate_inputs'
            %Unit 9b, round 2: the 'gate_inputs' record of THIS result,
            %computed earlier in the caller's session (the viewer, once per
            %window). Accepted so that callers get no bad_option, but the
            %label form IGNORES it and computes the record from REL (second
            %review of 999267d, finding 3; header, OPTS.gate_inputs). Only
            %the 'stored_record_check' service, which reads its OPTS itself,
            %uses such a record. Not a test seam, but a caller must pass the
            %record of the same REL.
            if isstruct(v) && isscalar(v) && isfield(v,'status') && isfield(v,'digest')
                O.gate_inputs = v;
            else
                bad{end+1} = 'bad_option:gate_inputs'; %#ok<AGROW>
            end
        case 'gate_fn'
            if isa(v,'function_handle')
                O.has_gate_fn = true;
                O.gate_fn = v;
                O.seams{end+1} = 'gate_fn';
            else
                bad{end+1} = 'bad_option:gate_fn'; %#ok<AGROW>
            end
        otherwise
            bad{end+1} = ['bad_option:' names{k}]; %#ok<AGROW>
    end
end
end

function [ok,n] = local_result_kind(REL)
ok = false;
n = [];
if ~(isstruct(REL) && isscalar(REL) && isfield(REL,'analysis') && ...
        isfield(REL,'family') && isfield(REL,'gammascale'))
    return
end
if ~(ischar(REL.family) && strcmp(REL.family,'gamma') && isequal(REL.gammascale,2) && ...
        ischar(REL.analysis))
    return
end
if strcmp(REL.analysis,'ic_diff_dynrel_trt')
    ok = true;
    n = 15;
elseif strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt')
    ok = true;
    n = 16;
end
end

function [T,source,bad] = local_table(O)
bad = cell(1,0);
source = 'shipped';
if O.has_table
    source = 'test_override';
    T = O.label_table;
else
    T = psyrat_gamma_difftrt_label_table();
end
fields = {'label','text','region','validated_fit_digest','validated_summary_digest'};
ok = isstruct(T) && isscalar(T) && isfield(T,'analysis15') && isfield(T,'analysis16');
if ok
    for name = {'analysis15','analysis16'}
        e = T.(name{1});
        ok = ok && isstruct(e) && isscalar(e) && all(isfield(e,fields));
    end
end
if ~ok
    bad{end+1} = 'label_table_malformed';
    T = [];
end
end

function lab = local_label_of(T,name)
%The shipped table has empty labels. Explicit historic labels can still be
%read when auditing an earlier table through the existing test seam.
lab = '';
e = local_get(T,name,[]);
v = lower(local_text(local_get(e,'label','')));
if any(strcmp(v,{'development_only','supported','experimental'}))
    lab = v;
end
end

function missing = local_entry_missing(T,name)
%Pre-freeze review, C2. The parts that an entry of the label table T whose
%label is above Development-only lacks (label table header, A COMPLETE
%ENTRY): 'text' when its text is empty or blank, 'record' when the table's
%T.record is empty or blank, and 'region.<dimension>' for each REQUIRED
%region dimension whose bound is [] or absent. The required dimensions are
%every dimension the table's header lists except strata, which it documents
%as optional. A bound that is set but malformed is not "missing": the
%region check reports it (region_bound_malformed) and step 1 withholds
%the validated label. A missing design value in the result is a separate notice. The text is never parsed for the
%sentences it should state; that is the duty of whoever fills the table.
%An empty cell (1-by-0) when nothing is missing. Never throws on a table
%that local_table accepted.
missing = cell(1,0);
e = local_get(T,name,[]);
if isempty(strtrim(local_text(local_get(e,'text',''))))
    missing{end+1} = 'text';
end
if isempty(strtrim(local_text(local_get(T,'record',''))))
    missing{end+1} = 'record';
end
region = local_get(e,'region',[]);
required = {'participants','occasions','moderators','trials_per_cell', ...
    'missing_cell_share','scores'};
for k = 1:numel(required)
    if isempty(local_get(region,required{k},[]))
        missing{end+1} = ['region.' required{k}]; %#ok<AGROW>
    end
end
end

function Q = local_stored_qualification(REL)
Q = [];
try
    q = REL.out.conv.gamma_difftrt_qualification;
    if isstruct(q) && isscalar(q) && isfield(q,'schema') && isequal(q.schema,1)
        Q = q;
    end
catch
    Q = [];
end
end

function C = local_stored_certificate(REL)
%[] when absent; false when present but of another schema; the record when
%it is schema 1.
try
    c = REL.out.gamma_difftrt_certificate;
    if isstruct(c) && isscalar(c) && isfield(c,'schema') && isequal(c.schema,1)
        C = c;
    else
        C = false;
    end
catch
    C = [];
end
end

% =========================================================================
% Output helpers
% =========================================================================

function L = local_template()
A = struct('applicable',false,'table_label','','label','', ...
    'status','not_assigned','text','','reasons',{cell(1,0)}, ...
    'numerically_qualified',[],'qualification_source','not_evaluated', ...
    'stored_default_verdict',[],'refitted',[],'outside_region',[], ...
    'region_unchecked',false, ...
    'region_notice',struct('evaluated',false,'outside',[],'unchecked',false,'reason','', ...
    'entries',struct('stratum',{},'quantity',{},'value',{},'bounds',{})), ...
    'mean_not_certified',[]);
C = struct('checked',false,'fit_status','','fit_digest','','fit_reasons',{cell(1,0)}, ...
    'summary_status','','summary_digest','','summary_reasons',{cell(1,0)}, ...
    'summary_at_fit_digest','','summary_changed_since_fit',[], ...
    'installed_fit_files_digest','','gate_inputs_same',[]);
L = struct('schema',1,'analysis','','result_analysis',[],'applicable',false, ...
    'result_key','','selection',[],'table_source','shipped','test_seams',{cell(1,0)},'reasons',{cell(1,0)}, ...
    'certificates',C,'gate_calls',0,'gate_record',[],'bound_gate_inputs_digest','', ...
    'errors',{cell(1,0)},'analysis15',A,'analysis16',A);
end

function L = local_all_development_only(L,reasons)
for name = {'analysis15','analysis16'}
    A = L.(name{1});
    if A.applicable
        if ~isempty(A.table_label)
            A.label = 'development_only';
            A.status = 'development_only';
        end
        A.text = '';
        A.reasons = reasons;
        L.(name{1}) = A;
    end
end
end

function L = local_fail_all(L,REL,reason)
%After an internal error: Development-only for every analysis the result
%holds, with the reason. Never throws.
try
    [ok,n] = local_result_kind(REL);
    if ok
        L.analysis = REL.analysis;
        L.result_analysis = n;
        L.applicable = true;
        L.analysis15.applicable = true;
        L.analysis16.applicable = (n == 16);
        if n ~= 16
            L.analysis16.status = 'not_applicable';
            L.analysis16.label = '';
        end
    end
catch
    %keep the template
end
L.errors = {reason};
L = local_all_development_only(L,{reason});
end

% =========================================================================
% Small helpers
% =========================================================================

function list = local_digest_list(v)
%The validated digests of a table entry: one digest (char) or several
%(cellstr: the original certificate and any certificate re-issued after the
%renewal battery passed, owner Ruling 3). Empty strings are dropped, so an
%empty entry accepts nothing.
list = local_cellstr(v);
list = list(~cellfun(@isempty,list));
end

function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function v = local_logical_or_empty(x)
v = [];
if (islogical(x) || isnumeric(x)) && isscalar(x) && ~isnan(double(x))
    v = logical(x);
end
end

function v = local_num(x)
v = [];
if (isnumeric(x) || islogical(x)) && isscalar(x) && isreal(x)
    v = double(x);
end
end

function c = local_cellstr(v)
c = cell(1,0);
if ischar(v)
    c = {v};
elseif iscell(v)
    keep = cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),v);
    c = reshape(cellfun(@char,v(keep),'UniformOutput',false),1,[]);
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
