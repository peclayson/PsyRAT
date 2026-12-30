function Q = psyrat_gamma_difftrt_gate_lines(REL,sel,check,varargin)
%PSYRAT_GAMMA_DIFFTRT_GATE_LINES On-screen and export words for the fit qualification of Gamma 15/16.
%
%  Q = psyrat_gamma_difftrt_gate_lines(REL)
%  Q = psyrat_gamma_difftrt_gate_lines(REL,sel)
%  Q = psyrat_gamma_difftrt_gate_lines(REL,sel,check)
%      the STORED record (fit time, default selection): sections below.
%
%  Q = psyrat_gamma_difftrt_gate_lines('fresh',REL,G,sel,where)
%      NOT FOR PRODUCT CALLERS (final review, Major 2): the gate record
%      alone cannot say whether the selection is qualified (the stored
%      fit's early check, the analysis-15 gate), so a gate met here reads
%      as qualified. The viewer and psyrat_report call 'evaluated' with the
%      resolver's whole output, which carries that state;
%      TestGammaDifftrtSensitivityDisplay fails if a file under subroutines
%      calls 'fresh'. Kept for tests and diagnosis.
%      A FRESH gate record: G is what psyrat_gamma_difftrt_gate (or the
%      resolver's L.gate_record) returned for the selection SEL, evaluated
%      now and NOT stored with the result; WHERE is 'view' or 'report' (the
%      words say "evaluated at view time" or "at report time"). The output
%      has the same fields as for the stored record; Q.viewer and
%      Q.run_line read "Fit qualification at this selection: the sampler and
%      precision gate was evaluated at <where> time for this selection and
%      passed | was met; n reported quantities ... | was not met
%      (...) | could not be evaluated (...); this verdict is not stored with
%      the result." The early convergence check is a fact of the stored fit,
%      not of this evaluation, and is not part of it.
%
%  Q = psyrat_gamma_difftrt_gate_lines('evaluated',REL,L,sel,where)
%      THE ENTRY FOR PRODUCT CALLERS after an evaluation on request. Example:
%          L = psyrat_gamma_difftrt_qualification(REL,sel);    %gate allowed
%          if ~isempty(L.gate_record)
%              Q = psyrat_gamma_difftrt_gate_lines('evaluated',REL,L,sel,'view');
%              line = Q.viewer;   details = Q.lines;   marks = Q.mean_not_certified;
%          end
%      The same for the RESOLVER'S OUTPUT L of an evaluation on request (the
%      viewer's question dialog, psyrat_report's 'evaluate_gate'): the
%      'fresh' words of L.gate_record with the state of the selection (a
%      gate met while the resolver did not qualify the selection reads "was
%      met, but the fit is not qualified (<reasons>)", in the line, the
%      details and Q.mean_not_certified alike), plus a last details line
%      for an eligible validated label, when available. When L holds no gate record (the
%      evaluation did not run, or failed), the line says so with the
%      resolver's status and reason codes and the assessment is unavailable.
%
%  w = psyrat_gamma_difftrt_gate_lines('code_words',code)
%      The words of one reason code ('code' or 'code:detail'), as every
%      line of this function prints it: each code of the policy's reason
%      lists and of finalize and the resolver has its own words; an unknown
%      code prints "a reason without a description here (<code>)".
%
%THREE STATES OF MARKED MEANS (unit 10c round 4). Q.mean_not_certified.state
%is 'qualified' (the gate met and the run qualified: only here is an
%interval called certified), 'unqualified' (the gate met, the run not
%qualified: "the fit is not qualified (<reasons>)", never "the gate was not
%met"; Q.mean_not_certified.why holds the reasons in words), 'gate_not_met',
%or 'earlier' (EARLIER CODE, below). The 'evaluated' entry has a fourth,
%'unknown' (second review of 999267d, finding 8): the gate was met, but the
%resolver left the driving analysis's numerically_qualified empty or did not
%give it (the table assigns no validated label, or the entry's provenance
%failed, while the other analysis of the result had the gate evaluated), so
%whether the run is qualified at this selection was not established. Those
%words say so and say nothing about the intervals, either way. Only an
%EXPLICIT true allows the 'qualified' words.
%
%WHAT THIS IS FOR. A Gamma analysis 15/16 fit is checked once, at fit time,
%by the sampler and precision gate of the release specification
%(psyrat_gamma_difftrt_gate), and the outcome is stored with the result by
%psyrat_gamma_difftrt_finalize in three records under REL.out.conv:
%     gamma_difftrt_qualification   the compact verdict (did the fit pass)
%     gamma_difftrt_refit           the refit history, one element per fit,
%                                   each holding that fit's full gate record
%     gamma_difftrt_gate            a reference to the gate record of the
%                                   final fit
%This function turns them into words: one or two sentences for the viewer's
%main window, the verdict of the run and one line per stratum for the
%prior-sensitivity header, a list of lines for a details window, and the
%per-quantity list of failures. It is presentation only. It READS the stored
%records and never evaluates the gate again (the gate costs a minute or more
%for a large analysis-16 result).
%
%INPUTS
%  REL    a result struct (psyrat_data.rel). Read only.
%  sel    the selection the viewer displays: [] or a scalar struct with any
%         of CI (interval width), obs (the trial n' request, [] for the
%         default rule), nocc (the occasion n' request: [], a number, or
%         'observed'), surface_target, reltype. [] means the selection the
%         viewer opens at.
%  check  optional: the output of
%         psyrat_gamma_difftrt_qualification('stored_record_check',REL),
%         passed by a caller that already has it (the viewer computes it
%         once per window, the report once per call). Omitted or [], it is
%         computed here when a run-time record exists. Q.record_check
%         returns the one used, so that the caller can keep it.
%
%DOES THE STORED RECORD BELONG TO THIS RESULT AND THIS CODE? The unit 9
%resolver's 'stored_record_check' service (psyrat_gamma_difftrt_
%qualification) says whether the fit certificate is bound to these b draws,
%whether the installed summary code is the code recorded at fit time,
%whether the gate's non-draw inputs are as at fit time, and whether the
%stored verdict was computed at the default selection. This file does not
%repeat those checks; it reads their verdict, and distinguishes three cases
%(coordinator's ruling of round 3; a reading that goes to the owner):
%  BELONGS      everything holds: the stored verdict is shown ("passed" or
%               "failed at fit time").
%  EARLIER CODE only the summary code differs (reasons exactly
%               {'summary_changed_since_fit'}, with the draws bound, the
%               gate inputs the same and the stored selection the default):
%               the stored verdict, the criteria, the failed-quantity list
%               and the refit history are shown, because they depend only
%               on the draws, under a first sentence that says the verdict
%               was recorded at fit time under the summary code installed
%               then, that the installed summary code differs, and that the
%               verdict has not been re-established for it. A stored pass
%               reads "met at fit time under earlier summary code; not
%               re-established", never "passed". Q.status is
%               'not_reestablished' and Q.stored_verdict 'passed' or
%               'failed'.
%  UNATTRIBUTED anything else (draws not bound, the record or certificate
%               missing, the gate inputs changed, the stored selection not
%               the default, the summary certificates unavailable): the
%               record cannot be attributed to this result, so the
%               assessment is unavailable; the refit history is listed as
%               recorded, without the word "passed".
%The word "passed" therefore appears only in the BELONGS case.
%
%THE DISPLAYED SELECTION AND THE STORED VERDICT. The gate was evaluated at
%the policy's default selection only (psyrat_gamma_difftrt_policy,
%default_selection: the interval width, the default trial-count rule and one
%occasion), at the population-marginal surface target (as the resolver,
%psyrat_gamma_difftrt_qualification, local_is_default, defines the default;
%an empty request takes the stored target, resolved by
%psyrat_gamma_difftrt_target), and for analysis 16 at all three coefficient
%kinds of the participant table. When the viewer displays another selection,
%the gate's verdict for the numbers on screen is NOT KNOWN, and the words say
%so. The coefficient-kind popup (reltype) is not treated as a different
%selection: the stored gate covered all three kinds.
%
%"PASSED" IS WRITTEN ONLY FOR A STORED PASS THAT BELONGS TO THIS RESULT.
%A verdict counts as a pass only when the record says qualified for the run
%(the driving analysis: 16 for an analysis-16 result, 15 otherwise); that
%verdict already requires the gate to have passed AND been evaluable, the
%early convergence check to have passed, and the final fit to be
%categorized as passed (psyrat_gamma_difftrt_finalize, "WHAT QUALIFIED MEANS
%HERE"). The verdict of the RUN always comes first (Q.run_line); a stratum
%whose own gate passed in a run that is not qualified says so in its line.
%
%OUTPUT, scalar struct Q (never throws; damage becomes "unavailable"):
%  Q.status    'passed', 'failed', 'not_reestablished' (EARLIER CODE),
%              'not_established' (the 'evaluated' entry's 'unknown' state),
%              'unavailable' or 'not_applicable' (not a Gamma 15/16 result:
%              every text field is then empty)
%  Q.stored_verdict
%              'passed' or 'failed' as the record says, in the BELONGS and
%              EARLIER CODE cases; '' otherwise
%  Q.viewer    one or two sentences for the viewer's main window
%  Q.run_line  the verdict of the run, one sentence, for export headers
%  Q.lines     N-by-1 cellstr: the details (verdict, selection, early check,
%              one line per stratum, the refit history)
%  Q.strata    1-by-S struct array (label, status, line): one line per
%              stratum
%  Q.history   N-by-1 cellstr: the refit history alone
%  Q.criteria  M-by-4 cell {stratum, criterion, quantities failed,
%              quantities unavailable}, one row per criterion that did not
%              pass in a stratum (the sampler criteria with NaN counts)
%  Q.failed    K-by-4 cell {stratum, quantity, outcome, reason codes}: the
%              per-quantity list of the final fit's gate, failed rows only
%  Q.selection_line
%              whether the displayed selection is the default one the
%              stored verdict belongs to ('' when there is no verdict)
%  Q.record_check
%              the stored-record check used ([] when none was needed)
%  Q.marked    K-by-4 cell {stratum, quantity, mark, k}: the quantities in
%              the gate state 'mean_not_certified' (gate record schema 2),
%              listed apart from the failed ones, over every coefficient
%              kind; quantity in words ("variance component s_io",
%              "participant 7, relative-error SEM (equivalence and
%              stability)"); mark is 'k at or above <max>' or 'k not
%              estimable', k the estimated k as text
%  Q.schema    the gate record's schema (1 or 2; NaN when no record)
%  Q.mean_not_certified
%              for the displays of the result tables
%              (psyrat_gamma_difftrt_mark_table): known (true when the marks
%              apply to the displayed selection: a record that belongs, at
%              the default selection, or a fresh record; false under EARLIER
%              summary code, whose marks are listed in the details and not
%              applied to the tables), count (the table rows marked at the
%              displayed coefficient kind, below), source (words that say
%              where the marks come from), entries (K-by-5 cell {stratum
%              index, stratum label, gate quantity name, 'khat_high' or
%              'khat_unavailable', k}), passed (the verdict the marks sit
%              in: a table note calls an interval certified only when
%              true), kind (the displayed coefficient kind, 0 for analysis
%              15), note (EARLIER CODE: the sentence that says the marks are
%              not applied; '' otherwise)
%
%THE COUNT SHOWN (coordinator's ruling 3 of unit 10c round 2). The gate of
%analysis 16 covers the participant table at all three coefficient kinds; the
%count shown with a verdict is the number of table rows marked at the
%DISPLAYED kind (sel.reltype, 3 when absent): the marked variance components
%plus the marked participant rows of that kind, never the sum over the three
%kinds. The details give the count by kind.
%
%SCHEMA 1 AND SCHEMA 2 (owner rulings of 2026-11-20). A gate record of
%schema 2 (G.schema == 2, and nothing else: a record that holds the column
%not_certified but says schema 1 is read as schema 1) has the state 'mean_not_certified': a quantity whose tail k
%is at or above the policy's maximum, or not estimable, passes every other
%criterion and does not fail the gate; its MEAN is marked not certified.
%In such a record the tail-k column (c_khat) no longer decides anything, so
%it is not counted among the criteria that failed, and the marked
%quantities are counted and listed apart. A run whose gate passed with n
%marked quantities reads "met ...; n reported quantities at this selection
%have their mean marked not certified (tail k): ...", never as a plain pass
%and never as a failure. In a run that did not pass, nothing is called
%certified: the marks read "in addition, the means of n reported quantities
%... crossed the tail-k rule" (ruling 1 of unit 10c round 2). A schema-1 record (a result
%fitted before the rulings) is read as before: a tail-k crossing there IS a
%failure of the gate, and nothing is marked. Schema 2 also adds the sampler
%criterion "no run of <cutoff> or more identical log-density values in any
%chain" (sampler.c_frozen, with the longest run per chain; the cutoff is the
%record's lp_frozen_run_min), shown among the sampler criteria whenever the
%record carries it.
%
%HOW THE COUNTS ARE MADE. For each stratum the gate record holds a
%per-quantity table (G.strata(s).quantities, one row per quantity) with one
%column per criterion (c_rhat, c_ess_bulk, ..., c_khat), each 'passed',
%'failed', 'unavailable' or 'not_applicable', and the row's reason codes. A
%quantity counts when it is gated, belongs to the driving analysis's set
%(column in15 or in16), and is not excluded as a structural constant. The
%NUMBER OF QUANTITIES that failed is reported, and the criteria separately:
%  - a criterion counts a quantity as failed when its column says 'failed';
%  - it counts it as unavailable only when its column says 'unavailable'
%    AND the row's reasons carry that criterion's own unavailable code
%    (rhat_unavailable, mcse_unavailable, ...);
%  - a failed quantity whose reasons carry no criterion code at all (no
%    draws, nonfinite draws, a constant chain, ...) is counted once, under
%    its own first reason code, and under no criterion. Without this rule a
%    quantity with no draws, whose nine criterion columns all read
%    'unavailable', would be counted under nine criteria.
%The three sampler criteria (divergent transitions, maximum tree depth,
%E-BFMI) are per stratum, not per quantity.
%
%Base MATLAB only. No random numbers, no state between calls, no file I/O.
%
% See also PSYRAT_GAMMA_DIFFTRT_SENSITIVITY_ROWS, PSYRAT_GAMMA_DIFFTRT_FINALIZE,
% PSYRAT_GAMMA_DIFFTRT_GATE, PSYRAT_GAMMA_DIFFTRT_QUALIFICATION,
% PSYRAT_STARTVIEW_DYNREL, PSYRAT_REPORT.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2
    sel = [];
end
if nargin < 3
    check = [];
end
Q = local_empty();
if ischar(REL) && strcmp(REL,'code_words')
    %('code_words',code): the words of one reason code (header, REASON CODES)
    Q = local_code_words(sel);
    return
end
if ischar(REL) && strcmp(REL,'evaluated')
    %('evaluated',REL,L,sel,where)
    where = 'view';
    fsel = [];
    if numel(varargin) >= 1; fsel = varargin{1}; end
    if numel(varargin) >= 2 && ischar(varargin{2}); where = varargin{2}; end
    try
        Q = local_evaluated(Q,sel,check,fsel,where);
    catch err
        Q = local_empty();
        Q.viewer = ['Fit qualification at this selection: the gate evaluated for it could ' ...
            'not be read (' local_id(err) '). It is not a pass.'];
        Q.run_line = Q.viewer;
        Q.lines = {Q.viewer};
    end
    return
end
if ischar(REL) && strcmp(REL,'fresh')
    %('fresh',REL,G,sel,where): the arguments shift by one (header)
    where = 'view';
    fsel = [];
    if numel(varargin) >= 1; fsel = varargin{1}; end
    if numel(varargin) >= 2 && ischar(varargin{2}); where = varargin{2}; end
    try
        Q = local_fresh(Q,sel,check,fsel,where);
    catch err
        Q = local_empty();
        Q.viewer = ['Fit qualification at this selection: the gate record evaluated for ' ...
            'it could not be read (' local_id(err) '). It is not a pass.'];
        Q.run_line = Q.viewer;
        Q.lines = {Q.viewer};
    end
    return
end
try
    Q = local_build(Q,REL,sel,check);
catch err
    %Anything unforeseen is "unavailable", never "passed".
    Q = local_empty();
    Q.status = 'unavailable';
    Q.viewer = ['Fit qualification: assessment unavailable (the stored records could ' ...
        'not be read: ' local_id(err) '). It is not a pass.'];
    Q.run_line = Q.viewer;
    Q.lines = {Q.viewer};
end
end

% =========================================================================
function Q = local_empty()
Q = struct('status','unavailable','viewer','','run_line','','lines',{cell(0,1)}, ...
    'strata',struct('label',{},'status',{},'line',{}), ...
    'history',{cell(0,1)},'criteria',{cell(0,4)},'failed',{cell(0,4)}, ...
    'selection_line','','record_check',[],'stored_verdict','', ...
    'marked',{cell(0,4)},'schema',NaN, ...
    'mean_not_certified',struct('known',false,'count',NaN,'source','', ...
    'entries',{cell(0,5)},'passed',false,'kind',0,'note','','state','','why',''));
end

% =========================================================================
function Q = local_build(Q,REL,sel,check)
%---- 1. Is this a Gamma 15/16 result? -------------------------------------
%The same four-field test the viewer, the table function and the gate use.
if ~local_is_gamma_difftrt(REL)
    Q.status = 'not_applicable';
    return
end
labels = local_labels(REL);
nstrata = numel(labels);
%Which analysis decides the run: 16 for an analysis-16 result (its gate
%contains that of analysis 15), 15 otherwise.
is16 = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
drv = 'analysis15';
nr = 15;
if is16
    drv = 'analysis16';
    nr = 16;
end
P = [];
try
    P = psyrat_gamma_difftrt_policy();
catch
    P = [];
end

%---- 2. The stored records --------------------------------------------------
q = [];
conv = local_get(local_get(REL,'out',[]),'conv',[]);
if isstruct(conv) && isscalar(conv) && isfield(conv,'gamma_difftrt_qualification') && ...
        isstruct(conv.gamma_difftrt_qualification) && isscalar(conv.gamma_difftrt_qualification)
    q = conv.gamma_difftrt_qualification;
end
H = local_get(conv,'gamma_difftrt_refit',[]);
G = local_gate_record(conv,H);

%---- 3. A legacy result: no verdict to show ---------------------------------
if isempty(q)
    Q = local_unavailable(Q,labels,['Fit qualification: assessment unavailable. This ' ...
        'result holds no readable record of the sampler and precision gate (saved before ' ...
        'the gate existed, or the record is damaged), so it cannot show whether the gate ' ...
        'was met; it is not taken to have met it.'],'no gate record is stored with this result');
    Q.history = {'Refit history: not recorded.'};
    Q.lines = [{Q.viewer}; Q.history];
    return
end

%---- 4. Does the record belong to these draws and this summary code? -------
%The resolver's own record checks (header); never repeated here.
if isempty(check)
    try
        check = psyrat_gamma_difftrt_qualification('stored_record_check',REL);
    catch
        check = [];
    end
end
Q.record_check = check;
belongs = isstruct(check) && isscalar(check) && isfield(check,'belongs') && ...
    isequal(check.belongs,true);
%EARLIER CODE (header): only the summary code differs from the code at fit
%time; everything that ties the record to these draws holds.
earlier = ~belongs && isstruct(check) && isscalar(check) && isfield(check,'reasons') && ...
    isequal(local_cellstr(check.reasons),{'summary_changed_since_fit'}) && ...
    isequal(local_get(check,'record_present',false),true) && ...
    isequal(local_get(check,'draws_bound',false),true) && ...
    isequal(local_get(check,'gate_inputs_same',false),true) && ...
    isequal(local_get(check,'stored_selection_default',false),true);
if earlier
    mode = 'earlier';
else
    mode = 'current';
end
if ~belongs && ~earlier
    why = {'stored_record_check_unavailable'};
    if isstruct(check) && isscalar(check) && isfield(check,'reasons')
        why = local_cellstr(check.reasons);
        if isempty(why)
            why = {'stored_record_check_unavailable'};
        end
    end
    mismatch = {'fit_certificate_not_bound_to_these_draws','summary_changed_since_fit', ...
        'stored_verdict_gate_inputs_changed'};
    if any(ismember(why,mismatch))
        verb = 'does not belong to these draws or this summary code';
    else
        verb = 'cannot be shown to belong to these draws and this summary code';
    end
    Q = local_unavailable(Q,labels,sprintf(['Fit qualification: assessment unavailable. ' ...
        'The stored gate record %s (%s); it is not taken to have met the gate.'], ...
        verb,strjoin(why,', ')),['the stored gate record ' verb]);
    [Q.history,~] = local_history(q,H,'unattributed',NaN);
    Q.lines = [{Q.viewer}; Q.history];
    return
end

%---- 5. The verdict of the run ----------------------------------------------
A = local_get(q,drv,struct());
passed = isequal(local_get(q,'qualified',false),true) && ...
    isequal(local_get(A,'qualified',false),true);
if passed
    Q.status = 'passed';
else
    Q.status = 'failed';
end
Q.stored_verdict = Q.status;
if earlier
    Q.status = 'not_reestablished';
end
codes = local_cellstr(local_get(A,'codes',{}));
%THREE STATES of a run with marked means (unit 10c round 4, Major 2): the
%gate met and the run qualified; the gate met but the run NOT qualified
%(the early check, the final category, a finalize error, the analysis-15
%gate): its words say "the fit is not qualified (reasons)" and never that
%the gate was not met; the gate not met.
gatemet = isequal(local_get(A,'gate_passed',false),true);
if earlier
    mstate = 'earlier';
elseif passed
    mstate = 'qualified';
elseif gatemet
    mstate = 'unqualified';
else
    mstate = 'gate_not_met';
end
mwhy = local_codes_text(codes);

%---- 6. Per stratum: sampler criteria, per-quantity counts, marked means --
crit = local_criteria();
X = local_scan(G,labels,drv,crit,is16,P);
counts_ok = X.ok;
Q.schema = X.schema;
Q.criteria = X.criteria;
Q.failed = X.failed;
Q.marked = X.marked;
%THE COUNT SHOWN TO A USER (coordinator's ruling 3 of unit 10c round 2): the
%table rows at the DISPLAYED coefficient kind, never the sum over the three
%kinds the stored gate covered: the marked variance components (any kind)
%plus the marked participant rows of the displayed kind. From the gate
%record when it can be read; else from the stored qualification
%(count_at_kind, or count for analysis 15; NaN there means unknown, never
%none); a record without the field predates the rulings, when nothing was
%marked.
kind = local_display_kind(sel,is16);
[isdefault,diffs] = local_selection(sel,REL,P);
if isdefault
    where = 'at this selection';
else
    where = 'at the default selection';
end
if counts_ok
    MC = local_counts_at(X.entries,kind,[],where);
else
    MC = local_counts_stored(local_get(local_get(q,drv,[]),'mean_not_certified',[]),kind, ...
        is16,true,where);
end
nmark = MC.n;
for s = 1:nstrata
    Q.strata(s).label = labels{s};
    Q.strata(s).status = 'unavailable';
    Q.strata(s).line = '';
    if ~counts_ok
        continue
    end
    Ss = X.strata(s);
    spassed = Ss.spassed;
    if earlier
        %EARLIER CODE: never "passed"; the stored outcome under the code of then
        Q.strata(s).status = 'not_reestablished';
        if spassed
            verdict = sprintf(['the analysis-%d gate of this stratum was met at fit time ' ...
                'under earlier summary code; not re-established'],nr);
            if ~passed
                verdict = sprintf('%s, and the run is not qualified (%s)',verdict, ...
                    local_codes_text(codes));
            end
        else
            verdict = sprintf(['the analysis-%d gate of this stratum failed at fit time ' ...
                'under earlier summary code'],nr);
        end
    elseif spassed && passed && local_counts_at(X.entries,kind,s,where).n > 0
        %met with marked means: never a plain pass
        Q.strata(s).status = 'passed';
        verdict = sprintf(['the analysis-%d gate of this stratum was met at fit time; %s'], ...
            nr,local_mark_words(local_counts_at(X.entries,kind,s,where),true));
    elseif spassed && passed
        Q.strata(s).status = 'passed';
        verdict = sprintf('the analysis-%d gate of this stratum passed at fit time',nr);
    elseif spassed
        %M1: never "passed" alone for a run that is not qualified; with
        %marked means it was "met" (ruling 1), never "passed"
        Q.strata(s).status = 'failed';
        sword = 'passed';
        if local_counts_at(X.entries,kind,s,where).n > 0
            sword = 'was met';
        end
        verdict = sprintf(['the analysis-%d gate of this stratum %s at fit time, but ' ...
            'the run is not qualified (%s)'],nr,sword,local_codes_text(codes));
    else
        Q.strata(s).status = 'failed';
        verdict = sprintf('the analysis-%d gate of this stratum failed at fit time',nr);
    end
    Q.strata(s).line = local_stratum_line(labels{s},verdict,Ss,crit,X.schema2,P, ...
        local_counts_at(X.entries,kind,s,where),passed && ~earlier);
end
if ~counts_ok
    %No gate record to count from: say so per stratum, with the run's codes.
    for s = 1:nstrata
        Q.strata(s).status = Q.status;
        Q.strata(s).line = sprintf(['Fit qualification, stratum %s: the run %s at fit time ' ...
            '(%s); per-quantity counts unavailable, the gate record is not stored.'], ...
            labels{s},local_verdict_word(passed,mode),local_codes_text(codes));
    end
    Q.criteria = cell(0,4);
    Q.failed = cell(0,4);
    Q.marked = cell(0,4);
end

%---- 7. The displayed selection (isdefault and diffs: step 6) ---------------
ciDefault = NaN;
if isstruct(P) && isfield(P,'default_selection') && isfield(P.default_selection,'CI')
    ciDefault = P.default_selection.CI;
end
if isdefault
    selline = 'The displayed selection is the default selection.';
else
    selline = sprintf(['The displayed selection differs from the default (%s). The gate ' ...
        'was not evaluated at it, so its verdict for the numbers on screen is not known.'], ...
        strjoin(diffs,'; '));
end
Q.selection_line = selline;
%The marks for the result tables apply to the displayed selection only when
%it is the default one the stored record was made at (header,
%Q.mean_not_certified).
%Under EARLIER summary code the stored names were matched under other code,
%so they are NOT applied to the tables; the note says where they are listed
%(coordinator's ruling 4 of unit 10c round 2; a READING).
Q.mean_not_certified = struct('known',counts_ok && isdefault && ~earlier,'count',nmark, ...
    'source','as recorded at fit time (default selection)','entries',{X.entries}, ...
    'passed',passed,'kind',kind,'note','','state',mstate,'why',mwhy);
if earlier && counts_ok && ~isempty(X.entries)
    %true on every carrier (round 4, minor: a report file has no details
    %window): the number, and that the marks are not applied here
    Q.mean_not_certified.note = sprintf(['The stored gate record, made under earlier ' ...
        'summary code, marked the mean of %d reported %s (over every coefficient kind) ' ...
        'not certified; the marks are not applied to this table, because the installed ' ...
        'summary code differs from the code at fit time.'],size(X.entries,1), ...
        local_plural(size(X.entries,1)));
end

%---- 8. The refit history ---------------------------------------------------
%a pass with marked means is "met", in the history too (never a plain pass)
hmode = mode;
if strcmp(mode,'current') && (passed || gatemet) && ~(isnumeric(nmark) && isscalar(nmark) && nmark == 0)
    hmode = 'marked';
end
[Q.history,fitsword] = local_history(q,H,hmode,X.cutoff);

%---- 9. The verdict of the run, and the viewer's sentences ------------------
earlierwords = ['Fit qualification: recorded at fit time under the summary code installed ' ...
    'then; the installed summary code differs, and the verdict has not been re-established ' ...
    'for it.'];
markwords = '';
if ~(isnumeric(nmark) && isscalar(nmark) && nmark == 0)
    %Ruling 1 (round 2): the words of a pass only for a pass that belongs
    markwords = ['; ' local_mark_words(MC,passed && ~earlier)];
end
if passed && earlier
    Q.run_line = sprintf(['%s Stored verdict: met at fit time under earlier summary code; ' ...
        'not re-established (default selection)%s; %s.'],earlierwords,markwords,fitsword);
    Q.viewer = [Q.run_line ' See Qualification details.'];
elseif passed && ~isempty(markwords)
    %Ruling 1: met, WITH the count; never a plain pass, never a failure
    Q.run_line = sprintf(['Fit qualification: the sampler and precision gate was met at fit ' ...
        'time (default selection)%s; %s.'],markwords,fitsword);
    Q.viewer = [Q.run_line ' See Qualification details.'];
elseif passed
    Q.run_line = sprintf(['Fit qualification: the sampler and precision gate passed at fit ' ...
        'time (default selection); %s.'],fitsword);
    Q.viewer = Q.run_line;
else
    %Each thing that was not met: the early check, the sampler criteria,
    %the quantities (their number, then the criteria and own reasons), the
    %stratum-level reasons. Every list is a 1-by-n row (m1: unique of an
    %empty cell is 0-by-1 on some releases, so each is reshaped).
    items = cell(1,0);
    if ~isequal(local_get(q,'early_check_passed',false),true)
        items{end+1} = 'early convergence check not met';
    end
    if counts_ok
        sampler_bad = reshape(unique(X.sampler_bad,'stable'),1,[]);
        if ~isempty(sampler_bad)
            items{end+1} = ['sampler criterion failed: ' strjoin(sampler_bad,'; ')];
        end
        if X.total_q > 0
            items{end+1} = local_quantity_words(X.total_q,X.total_fail,X.total_unav, ...
                X.total_own,crit,3);
        end
        stratum_bad = reshape(unique(X.stratum_bad,'stable'),1,[]);
        if ~isempty(stratum_bad)
            items{end+1} = ['stratum-level reasons: ' ...
                strjoin(local_reason_list_words(stratum_bad),', ')];
        end
    end
    if isempty(items) || ~counts_ok
        %the run failed for a reason no count shows (a run that is not
        %qualified although its gate passed, a finalize error, ...): the
        %run's own codes
        items{end+1} = ['reasons ' local_codes_text(codes)];
    end
    if ~isempty(markwords)
        %Ruling 1 (round 2): in a run that did not pass nothing is certified;
        %the marks are kept as "in addition ... crossed the tail-k rule"
        items{end+1} = local_mark_words(MC,false);
    end
    if earlier
        Q.run_line = sprintf(['%s Stored verdict: failed at fit time under earlier summary ' ...
            'code (default selection): %s; %s.'],earlierwords,strjoin(items,'; '),fitsword);
    else
        Q.run_line = sprintf('Fit qualification: failed at fit time (default selection): %s; %s.', ...
            strjoin(items,'; '),fitsword);
    end
    Q.viewer = [Q.run_line ' See Qualification details.'];
end
if ~isdefault
    Q.viewer = sprintf('%s Not evaluated at the displayed selection (%s).',Q.viewer, ...
        strjoin(diffs,'; '));
end

%---- 10. The details --------------------------------------------------------
L = {};
if isfinite(ciDefault)
    defwords = sprintf(['%g%% intervals, the default D-study projection, the ' ...
        'population-marginal surface target'],100*ciDefault);
else
    defwords = 'the policy''s default selection';
end
if is16
    defwords = [defwords ', all three coefficient kinds'];
end
verdictword = local_verdict_word(passed,mode);
if passed && ~earlier && ~isempty(markwords)
    verdictword = ['met' markwords];
end
if earlier
    verdictword = ['not re-established for the installed summary code (stored verdict: ' ...
        verdictword ')'];
end
L{end+1,1} = sprintf(['Fit qualification of this Gamma analysis %d result: %s. The sampler ' ...
    'and precision gate was evaluated once, at fit time, at the default selection (%s); ' ...
    'the viewer reads the stored record and does not evaluate it again.'],nr, ...
    verdictword,defwords);
L{end+1,1} = Q.run_line;
L{end+1,1} = selline;
if isequal(local_get(q,'early_check_passed',false),true)
    L{end+1,1} = 'Early convergence check of the final fit (R-hat and ESS, psyrat_checkconv): met.';
else
    L{end+1,1} = 'Early convergence check of the final fit (R-hat and ESS, psyrat_checkconv): not met.';
end
if is16
    %The GATE of analysis 15 (gate_passed: passed and evaluable), not its
    %qualification, which also requires the early check; the early check has
    %its own line above (external review, finding 5).
    A15 = local_get(q,'analysis15',struct());
    g15 = isequal(local_get(A15,'gate_passed',false),true);
    w15 = local_verdict_word(g15,mode);
    %its own marked rows: the variance components (round 2, minor)
    M15 = MC;
    M15.n = MC.nvar;
    M15.npart = 0;
    if g15 && strcmp(mode,'current') && counts_ok && MC.nvar > 0
        w15 = ['met; ' local_mark_words(M15,true)];
    end
    L{end+1,1} = sprintf(['Analysis-15 gate of this result (group surface and variance ' ...
        'components; the gate alone, the early check is reported above): %s.'],w15);
end
if ~passed
    L{end+1,1} = sprintf('Reasons of the run: %s.',local_codes_text(codes));
end
for s = 1:numel(Q.strata)
    L{end+1,1} = Q.strata(s).line; %#ok<AGROW>
end
L = [L; local_marked_lines(Q.marked,X.entries,mstate,is16,mwhy)];
if ~isempty(Q.mean_not_certified.note)
    L{end+1,1} = Q.mean_not_certified.note;
end
errs = local_cellstr(local_get(q,'errors',{}));
if ~isempty(errs)
    L{end+1,1} = sprintf('Errors recorded while the qualification was stored: %s.', ...
        strjoin(errs,'; '));
end
Q.lines = [L; Q.history];
end

% =========================================================================
function Q = local_evaluated(Q,REL,L,sel,where)
%The resolver's output L of an evaluation on request (header, 'evaluated').
own = 'analysis15';
if isstruct(REL) && isfield(REL,'analysis') && strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt')
    own = 'analysis16';
end
A = local_get(L,own,struct());
G = local_get(L,'gate_record',[]);
if isstruct(G) && isscalar(G)
    %The resolver's verdict for this selection also requires the stored
    %fit's early check (and, for analysis 16, the analysis-15 gate): a gate
    %met in a run that is not qualified is the middle state (round 4,
    %Major 2), with the resolver's reasons in words.
    notq = '';
    nq = local_get(A,'numerically_qualified',[]);
    if isequal(nq,false)
        why = local_cellstr(local_get(A,'reasons',{}));
        why = why(~strcmp(why,'gate_not_passed_for_selection'));
        if ~isempty(why)
            notq = local_codes_text(why);
        else
            notq = local_codes_text({'gate_not_passed_for_selection'});
        end
    end
    %Second review of 999267d, finding 8: only an EXPLICIT true allows the
    %qualified (certified) words. Anything else that is not an explicit false
    %([] or a missing field: the resolver did not decide this analysis at
    %this selection) is the 'unknown' state, because the gate record alone
    %cannot say whether the run is qualified (the stored fit's early check;
    %for analysis 16 also the analysis-15 gate).
    unknown = ~isequal(nq,true) && ~isequal(nq,false);
    Q = local_fresh(Q,REL,G,sel,where,notq,unknown);
else
    codes = local_cellstr(local_get(A,'reasons',{}));
    Q.status = 'unavailable';
    Q.viewer = sprintf(['Fit qualification at this selection: the sampler and precision ' ...
        'gate could not be evaluated at %s time for this selection (reasons: %s); ' ...
        'nothing is stored with the result.'],where,local_codes_text(codes));
    Q.run_line = Q.viewer;
    Q.lines = {Q.viewer};
end
label = local_text(local_get(A,'label',''));
status = local_text(local_get(A,'status',''));
%The shipped analysis has no maturity label. Its numerical fit qualification
%above remains available regardless of whether any label has been assigned.
if isempty(label) || ~strcmp(status,'validated_label')
    return
end
Q.lines{end+1,1} = sprintf('Label for this selection: %s.',local_label_status_words(label,status));
if strcmp(status,'validated_label')
    %Pre-freeze review, C8: the label table's text line and the
    %tested-region notice of this label, as every other carrier prints them
    %(psyrat_gamma_difftrt_lines), so that one evaluation prints one label
    %everywhere. The text comes before the general clause, as on the
    %primary label line; the notice after it. A notice that cannot be read
    %removes this label line and leaves the numerical verdict above.
    try
        line = Q.lines{end};
        txt = local_text(local_get(A,'text',''));
        if ~isempty(txt)
            line = [line ' ' txt];
        end
        %the general clause follows every validated label (ruling 2a)
        line = [line ' ' psyrat_gamma_difftrt_lines('general_clause')];
        notes = psyrat_gamma_difftrt_lines('region_notice',A);
        for k = 1:numel(notes)
            line = [line ' ' notes{k}]; %#ok<AGROW>
        end
        Q.lines{end} = line;
    catch
        Q.lines(end) = [];
    end
end
end

% =========================================================================
function Q = local_fresh(Q,REL,G,sel,where,notq,unknown)
%A FRESH gate record (header: 'fresh'): evaluated now for the selection SEL,
%not stored with the result. The words say where and when it was evaluated
%and that it is not stored; the verdict is the gate's alone (the early
%convergence check belongs to the stored fit). Marked means are counted and
%listed as for the stored record, and Q.mean_not_certified applies to SEL.
%NOTQ (the 'evaluated' entry): '' or the reasons, in words, for which the
%resolver did not qualify the selection although the gate may have been
%met (the middle state; round 4, Major 2).
%UNKNOWN (the 'evaluated' entry; second review of 999267d, finding 8): true
%when the resolver did not establish whether the selection is qualified. A
%met gate is then the 'unknown' state, worded without any claim about the
%intervals. The 'fresh' entry passes neither and keeps its words.
if nargin < 6
    notq = '';
end
if nargin < 7
    unknown = false;
end
if ~local_is_gamma_difftrt(REL)
    Q.status = 'not_applicable';
    return
end
labels = local_labels(REL);
is16 = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
drv = 'analysis15';
nr = 15;
if is16
    drv = 'analysis16';
    nr = 16;
end
P = [];
try
    P = psyrat_gamma_difftrt_policy();
catch
    P = [];
end
if ~(isstruct(G) && isscalar(G))
    error('psyrat:gateLines:freshRecord','No gate record was given.');
end
crit = local_criteria();
X = local_scan(G,labels,drv,crit,is16,P);
Q.schema = X.schema;
Q.criteria = X.criteria;
Q.failed = X.failed;
Q.marked = X.marked;
A = local_get(G,drv,struct());
gpassed = isequal(local_get(A,'passed',false),true);
evaluable = isequal(local_get(A,'evaluable',false),true);
codes = local_cellstr(local_get(A,'codes',{}));
kind = local_display_kind(sel,is16);
%(the count's own phrase; WHERE, the argument, is 'view' or 'report' and
%must not be overwritten: integ-det-a)
atsel = 'at this selection';
if X.ok
    MC = local_counts_at(X.entries,kind,[],atsel);
else
    %a record without the state predates the rulings: nothing marked
    MC = local_counts_stored(local_get(A,'mean_not_certified',[]),kind,is16, ...
        ~X.schema2 && ~isfield(A,'mean_not_certified'),atsel);
end
nmark = MC.n;
passedf = gpassed && evaluable;
if passedf && unknown
    mstate = 'unknown';
elseif passedf && ~isempty(notq)
    mstate = 'unqualified';
elseif passedf
    mstate = 'qualified';
else
    mstate = 'gate_not_met';
end
mwhy = notq;
if strcmp(mstate,'unknown')
    %(finding 8) the gate met, the qualification of the selection unknown:
    %neither "passed" nor "not qualified", and nothing called certified
    Q.status = 'not_established';
    verdict = ['was met, but whether the fit is qualified at this selection was ' ...
        'not established'];
    if ~(isnumeric(nmark) && isscalar(nmark) && nmark == 0)
        verdict = [verdict '; ' local_mark_words(MC,false)];
    end
elseif passedf && ~isempty(notq)
    %the middle state: the gate met, the selection not qualified
    Q.status = 'failed';
    verdict = ['was met, but the fit is not qualified (' notq ')'];
    if ~(isnumeric(nmark) && isscalar(nmark) && nmark == 0)
        verdict = [verdict '; ' local_mark_words(MC,false)];
    end
elseif passedf
    Q.status = 'passed';
    if isnumeric(nmark) && isscalar(nmark) && nmark == 0
        verdict = 'passed';
    else
        verdict = ['was met; ' local_mark_words(MC,true)];
    end
elseif ~evaluable
    Q.status = 'unavailable';
    verdict = ['could not be evaluated (' local_codes_text(codes) ')'];
else
    Q.status = 'failed';
    items = cell(1,0);
    if X.ok
        sb = reshape(unique(X.sampler_bad,'stable'),1,[]);
        if ~isempty(sb)
            items{end+1} = ['sampler criterion failed: ' strjoin(sb,'; ')];
        end
        if X.total_q > 0
            items{end+1} = local_quantity_words(X.total_q,X.total_fail,X.total_unav, ...
                X.total_own,crit,3);
        end
        rb = reshape(unique(X.stratum_bad,'stable'),1,[]);
        if ~isempty(rb)
            items{end+1} = ['stratum-level reasons: ' strjoin(local_reason_list_words(rb),', ')];
        end
    end
    if isempty(items)
        items{end+1} = ['reasons ' local_codes_text(codes)];
    end
    if ~(isnumeric(nmark) && isscalar(nmark) && nmark == 0)
        items{end+1} = local_mark_words(MC,false);
    end
    verdict = ['was not met (' strjoin(items,'; ') ')'];
end
Q.run_line = sprintf(['Fit qualification at this selection: the sampler and precision gate ' ...
    'was evaluated at %s time for this selection and %s; this verdict is not stored with ' ...
    'the result.'],where,verdict);
Q.viewer = Q.run_line;
Q.selection_line = 'The gate was evaluated at the displayed selection.';
L = {Q.run_line};
for s = 1:numel(labels)
    Q.strata(s).label = labels{s};
    if ~X.ok
        Q.strata(s).status = Q.status;
        Q.strata(s).line = sprintf(['Fit qualification at this selection, stratum %s: ' ...
            'per-quantity counts unavailable (the gate record cannot be read).'],labels{s});
    else
        Ss = X.strata(s);
        Ms = local_counts_at(X.entries,kind,s,atsel);
        if Ss.spassed && strcmp(mstate,'qualified') && Ms.n > 0
            Q.strata(s).status = 'passed';
            sv = sprintf('the analysis-%d gate of this stratum was met at this selection; %s', ...
                nr,local_mark_words(Ms,true));
        elseif Ss.spassed && Ms.n > 0
            %met with marked means in a selection that is not qualified:
            %"met", never "passed" (ruling 1)
            Q.strata(s).status = 'failed';
            if strcmp(mstate,'unqualified')
                rest = sprintf('the fit is not qualified (%s)',mwhy);
            elseif strcmp(mstate,'unknown')
                %(finding 8)
                rest = 'whether the fit is qualified at this selection was not established';
            else
                rest = 'the gate of the run was not met';
            end
            sv = sprintf('the analysis-%d gate of this stratum was met at this selection, but %s', ...
                nr,rest);
        elseif Ss.spassed
            Q.strata(s).status = 'passed';
            sv = sprintf('the analysis-%d gate of this stratum passed at this selection',nr);
        else
            Q.strata(s).status = 'failed';
            sv = sprintf('the analysis-%d gate of this stratum failed at this selection',nr);
        end
        Q.strata(s).line = local_stratum_line(labels{s},sv,Ss,crit,X.schema2,P,Ms, ...
            strcmp(mstate,'qualified'));
    end
    L{end+1,1} = Q.strata(s).line; %#ok<AGROW>
end
Q.lines = [L; local_marked_lines(Q.marked,X.entries,mstate,is16,mwhy)];
Q.mean_not_certified = struct('known',X.ok,'count',nmark, ...
    'source',sprintf('evaluated at %s time for this selection',where), ...
    'entries',{X.entries},'passed',strcmp(mstate,'qualified'),'kind',kind,'note','', ...
    'state',mstate,'why',mwhy);
end

% =========================================================================
function Q = local_unavailable(Q,labels,sentence,why)
%"Assessment unavailable" for the run and every stratum (no record, or a
%record that does not belong to these draws or this code). Never "passed",
%never "failed".
Q.status = 'unavailable';
Q.viewer = sentence;
Q.run_line = sentence;
Q.selection_line = '';
Q.criteria = cell(0,4);
Q.failed = cell(0,4);
for s = 1:numel(labels)
    Q.strata(s).label = labels{s};
    Q.strata(s).status = 'unavailable';
    Q.strata(s).line = sprintf('Fit qualification, stratum %s: assessment unavailable (%s).', ...
        labels{s},why);
end
end

% =========================================================================
function G = local_gate_record(conv,H)
%The full gate record of the final fit: the element of the refit history the
%stored reference points to, or the record kept in the reference itself when
%the history did not hold it (psyrat_gamma_difftrt_finalize,
%local_gate_reference), or, with no reference, the last fit's record. [] when
%none can be read.
G = [];
GR = local_get(conv,'gamma_difftrt_gate',[]);
attempts = local_get(H,'attempts',[]);
k = local_get(GR,'attempt',NaN);
if isstruct(attempts) && isfield(attempts,'gate') && isnumeric(k) && isscalar(k) && ...
        isfinite(k) && k >= 1 && k <= numel(attempts) && isequal(local_get(GR,'found',false),true)
    G = attempts(k).gate;
elseif isstruct(GR) && isscalar(GR) && isfield(GR,'record') && ~isempty(GR.record)
    G = GR.record;
elseif isstruct(attempts) && ~isempty(attempts) && isfield(attempts,'gate')
    G = attempts(end).gate;
end
if ~(isstruct(G) && isscalar(G))
    G = [];
end
end

% =========================================================================
function crit = local_criteria()
%The per-quantity criterion columns of the gate's table, with the words the
%display uses, the gate's failure code and its unavailable code
%(psyrat_gamma_difftrt_gate, local_criteria; the codes are stable there).
crit = { ...
    'c_rhat',          'R-hat',                     'rhat_high',          'rhat_unavailable'; ...
    'c_ess_bulk',      'bulk ESS',                  'ess_bulk_low',       'ess_bulk_unavailable'; ...
    'c_ess_tail',      'tail ESS',                  'ess_tail_low',       'ess_tail_unavailable'; ...
    'c_mcse_abs',      'MCSE (absolute)',           'mcse_abs_high',      'mcse_unavailable'; ...
    'c_mcse_rel_mean', 'MCSE relative to the mean', 'mcse_rel_mean_high', 'mcse_unavailable'; ...
    'c_mcse_rel_sd',   'MCSE relative to the SD',   'mcse_rel_sd_high',   'mcse_unavailable'; ...
    'c_ess_lower',     'ESS at the lower endpoint', 'ess_endpoint_low',   'ess_endpoint_unavailable'; ...
    'c_ess_upper',     'ESS at the upper endpoint', 'ess_endpoint_low',   'ess_endpoint_unavailable'; ...
    'c_khat',          'tail k',                    'khat_high',          'khat_unavailable'};
end

% =========================================================================
function C = local_counts(st,drv,crit,schema2)
%Counts of one stratum's per-quantity table (header, "HOW THE COUNTS ARE
%MADE"). C.ok is false when the table cannot be read. SCHEMA2: the tail-k
%column decides nothing (header, SCHEMA 1 AND SCHEMA 2) and is not counted;
%the rows in the state 'mean_not_certified' are returned in C.marked
%({name, kind, k}).
C = struct('ok',false,'nf',zeros(1,size(crit,1)),'nu',zeros(1,size(crit,1)), ...
    'ngated',0,'nfailed',0,'failedrows',{cell(0,3)},'own',struct('code',{},'n',{}), ...
    'marked',{cell(0,3)});
qt = local_get(st,'quantities',[]);
if ~istable(qt)
    return
end
names = qt.Properties.VariableNames;
setcol = 'in15';
if strcmp(drv,'analysis16')
    setcol = 'in16';
end
need = [{'name','gated','outcome','reason',setcol} crit(:,1)'];
if ~all(ismember(need,names))
    return
end
inset = logical(qt.gated) & logical(qt.(setcol)) & ~strcmp(qt.outcome,'excluded');
C.ngated = nnz(inset);
%the reason codes of every row (the text before the first colon of each
%';'-separated reason)
K = height(qt);
rcodes = cell(K,1);
for i = 1:K
    parts = strsplit(char(qt.reason{i}),';');
    parts = parts(~cellfun(@isempty,parts));
    rcodes{i} = cellfun(@(x) strtok(x,':'),parts,'UniformOutput',false);
end
critcodes = unique([crit(:,3); crit(:,4)]);
for k = 1:size(crit,1)
    if schema2 && strcmp(crit{k,1},'c_khat')
        continue   %a mark, not a criterion of the gate (schema 2)
    end
    v = qt.(crit{k,1});
    C.nf(k) = nnz(inset & strcmp(v,'failed'));
    hasun = cellfun(@(r) any(strcmp(r,crit{k,4})),rcodes);
    C.nu(k) = nnz(inset & strcmp(v,'unavailable') & hasun);
end
bad = inset & strcmp(qt.outcome,'failed');
C.nfailed = nnz(bad);
idx = find(bad);
C.failedrows = cell(numel(idx),3);
for k = 1:numel(idx)
    i = idx(k);
    C.failedrows(k,:) = {char(qt.name{i}),char(qt.outcome{i}),char(qt.reason{i})};
    %a failed quantity with no criterion code: once, under its first code
    if ~any(ismember(rcodes{i},critcodes))
        code = 'reason not recorded';
        if ~isempty(rcodes{i})
            code = rcodes{i}{1};
        end
        C.own = local_add_own(C.own,struct('code',code,'n',1));
    end
end
if schema2
    idx = find(inset & strcmp(qt.outcome,'mean_not_certified'));
    hasmark = ismember('not_certified',names);
    haskhat = ismember('khat',names);
    C.marked = cell(numel(idx),3);
    for k = 1:numel(idx)
        i = idx(k);
        kind = 'khat_high';
        if hasmark && ~isempty(qt.not_certified{i})
            kind = char(qt.not_certified{i});
        end
        kv = NaN;
        if haskhat
            kv = double(qt.khat(i));
        end
        C.marked(k,:) = {char(qt.name{i}),kind,kv};
    end
end
C.ok = true;
end

% =========================================================================
function X = local_scan(G,labels,drv,crit,is16,P)
%Every stratum of a gate record G: the counts (local_counts), the sampler
%criteria, the stratum-level reasons, the stratum gate, and the marked
%means; plus the totals over the strata and the tables of the output.
nstrata = numel(labels);
X = struct('ok',false,'schema',NaN,'schema2',false,'strata',[], ...
    'total_fail',zeros(1,size(crit,1)),'total_unav',zeros(1,size(crit,1)), ...
    'total_own',struct('code',{},'n',{}),'total_q',0,'sampler_bad',{cell(1,0)}, ...
    'stratum_bad',{cell(1,0)},'criteria',{cell(0,4)},'failed',{cell(0,4)}, ...
    'marked',{cell(0,4)},'entries',{cell(0,5)},'cutoff',NaN);
if ~(isstruct(G) && isscalar(G) && isfield(G,'strata') && numel(G.strata) >= nstrata)
    return
end
sch = local_get(G,'schema',NaN);
if isnumeric(sch) && isscalar(sch)
    X.schema = double(sch);
end
%Schema 2 is read from G.schema alone (round 2, minor): a record that holds
%the column not_certified but says schema 1 is read as schema 1, where a
%tail-k crossing is a failure.
X.schema2 = isequal(X.schema,2);
S = struct('C',{},'sline',{},'sbad',{},'sreasons',{},'spassed',{},'nmark',{}, ...
    'nkhigh',{},'nkunav',{});
for s = 1:nstrata
    st = G.strata(s);
    C = local_counts(st,drv,crit,X.schema2);
    if ~C.ok
        return
    end
    [sline,sbad,cut] = local_sampler(local_get(st,'sampler',struct()));
    if ~isfinite(X.cutoff) && isfinite(cut)
        X.cutoff = cut;
    end
    sreasons = local_cellstr(local_get(st,'reasons',{}));
    if is16
        sreasons = [sreasons local_cellstr(local_get(st,'reasons16',{}))]; %#ok<AGROW>
    end
    sgate = local_get(st,drv,struct());
    kinds = C.marked(:,2)';
    S(s) = struct('C',C,'sline',sline,'sbad',{sbad},'sreasons',{sreasons}, ...
        'spassed',isequal(local_get(sgate,'passed',false),true), ...
        'nmark',size(C.marked,1),'nkhigh',nnz(strcmp(kinds,'khat_high')), ...
        'nkunav',nnz(strcmp(kinds,'khat_unavailable')));
    X.total_fail = X.total_fail + C.nf;
    X.total_unav = X.total_unav + C.nu;
    X.total_q = X.total_q + C.nfailed;
    X.total_own = local_add_own(X.total_own,C.own);
    for k = 1:numel(sbad)
        X.sampler_bad{end+1} = sbad{k};
        X.criteria(end+1,:) = {labels{s},sbad{k},NaN,NaN};
    end
    for k = 1:size(crit,1)
        if C.nf(k) > 0 || C.nu(k) > 0
            X.criteria(end+1,:) = {labels{s},crit{k,2},C.nf(k),C.nu(k)};
        end
    end
    for k = 1:size(C.failedrows,1)
        X.failed(end+1,:) = [labels(s), C.failedrows(k,:)];
    end
    for k = 1:size(C.marked,1)
        [mark,ktext] = local_mark_text(C.marked{k,2},C.marked{k,3},P);
        X.marked(end+1,:) = {labels{s},local_quantity_name_words(C.marked{k,1}),mark,ktext};
        X.entries(end+1,:) = {s,labels{s},C.marked{k,1},C.marked{k,2},C.marked{k,3}};
    end
    X.stratum_bad = [X.stratum_bad sreasons];
end
X.strata = S;
X.ok = true;
end

function line = local_stratum_line(label,verdict,Ss,crit,schema2,P,Ms,passed)
%One stratum's line: verdict, sampler, quantities, marked means (schema 2,
%counted at the displayed coefficient kind: Ms), stratum-level reasons. In a
%run that did not pass, nothing is called certified (ruling 1, round 2).
C = Ss.C;
qwords = local_quantity_words(C.nfailed,C.nf,C.nu,C.own,crit,Inf);
if isempty(Ss.sreasons)
    rwords = 'none';
else
    rwords = strjoin(local_reason_list_words(Ss.sreasons),'; ');
end
mwords = '';
if schema2
    if Ms.n == 0 && passed
        mwords = ' Mean not certified: none.';
    elseif Ms.n > 0
        detail = sprintf('tail k at or above %s: %d; k not estimable: %d', ...
            local_khat_max(P),Ms.nkhigh,Ms.nkunav);
        if passed
            mwords = sprintf(' Mean not certified %s: %s (%s).',Ms.where, ...
                local_breakdown(Ms),detail);
        else
            mwords = sprintf([' In addition, the means of these reported quantities %s ' ...
                'crossed the tail-k rule: %s (%s).'],Ms.where,local_breakdown(Ms),detail);
        end
    end
end
line = sprintf(['Fit qualification, stratum %s: %s. Sampler: %s. Quantities: %d gated, ' ...
    '%s.%s Stratum-level reasons: %s.'],label,verdict,Ss.sline,C.ngated,qwords,mwords,rwords);
end

function kind = local_display_kind(sel,is16)
%The coefficient kind of the displayed participant table (1 equivalence,
%2 stability, 3 equivalence and stability; the viewer opens at 3). 0 for an
%analysis-15 result, which has no participant rows in its gate set.
kind = 0;
if ~is16
    return
end
kind = 3;
r = local_get(sel,'reltype',[]);
if isnumeric(r) && isscalar(r) && any(r == 1:3)
    kind = double(r);
end
end

function M = local_counts_at(entries,kind,s,where)
%THE COUNT SHOWN TO A USER (ruling 3 of unit 10c round 2): the table rows
%marked at the displayed coefficient kind KIND, in stratum S ([] for all
%strata): the variance-table rows (marked once, for every kind) plus the
%participant rows of that kind. nkind holds the participant rows of each of
%the three kinds, for the details.
M = struct('known',true,'n',0,'nvar',0,'npart',0,'nkhigh',0,'nkunav',0, ...
    'nkind',zeros(1,3),'where',where);
tags = {'CE','CS','CES'};
for k = 1:size(entries,1)
    if ~isempty(s) && ~isequal(entries{k,1},s)
        continue
    end
    nm = entries{k,3};
    t = 0;
    if strncmp(nm,'participant.',numel('participant.'))
        parts = strsplit(nm,'.');
        t = find(strcmp(tags,parts{2}),1);
        if isempty(t)
            t = -1;     %a participant row of no known kind: never counted
        end
    end
    if t > 0
        M.nkind(t) = M.nkind(t) + 1;
    end
    if t == 0 || (t > 0 && t == kind)
        if t == 0
            M.nvar = M.nvar + 1;
        else
            M.npart = M.npart + 1;
        end
        if strcmp(entries{k,4},'khat_unavailable')
            M.nkunav = M.nkunav + 1;
        else
            M.nkhigh = M.nkhigh + 1;
        end
    end
end
M.n = M.nvar + M.npart;
end

function M = local_counts_stored(m,kind,is16,absentzero,where)
%The same count from the stored qualification's mean_not_certified (count:
%table rows over every kind; count_at_kind: 1-by-3; n_participant_rows),
%when the gate record cannot be read. ABSENTZERO: a record without the field
%predates the rulings, when nothing could be marked. Unknown is NaN, never 0.
M = struct('known',false,'n',NaN,'nvar',NaN,'npart',NaN,'nkhigh',NaN,'nkunav',NaN, ...
    'nkind',NaN(1,3),'where',where);
if isempty(m) && absentzero
    M = struct('known',true,'n',0,'nvar',0,'npart',0,'nkhigh',0,'nkunav',0, ...
        'nkind',zeros(1,3),'where',where);
    return
end
if ~(isstruct(m) && isscalar(m))
    return
end
c = local_get(m,'count',[]);
np = local_get(m,'n_participant_rows',[]);
if ~(isnumeric(np) && isscalar(np))
    %the stored qualification keeps the names ('stratum <s>: <name>'), not
    %this number (psyrat_gamma_difftrt_finalize): counted from them
    np = nnz(~cellfun(@isempty,regexp(local_cellstr(local_get(m,'quantities',{})), ...
        '^(stratum [^:]*: )?participant\.','once')));
end
ck = local_get(m,'count_at_kind',[]);
okc = isnumeric(c) && isscalar(c) && isfinite(c);
if ~is16
    %analysis 15: its count holds no participant rows
    if okc
        M.known = true;
        M.n = double(c);
        M.nvar = double(c);
        M.npart = 0;
    end
    return
end
%Only the entry of the displayed kind need be known (round 4, Major 1): a
%gate evaluated at one kind leaves the other two NaN (gate, count_at_kind)
%or [] (the resolver's copy, a 1-by-3 cell).
ckk = local_kind_entry(ck,kind);
if okc && isnumeric(np) && isscalar(np) && isfinite(np) && isfinite(ckk)
    M.known = true;
    M.nvar = double(c) - double(np);
    M.n = ckk;
    M.npart = M.n - M.nvar;
    for j = 1:3
        M.nkind(j) = local_kind_entry(ck,j) - M.nvar;
    end
end
end

function v = local_kind_entry(ck,kind)
%Entry KIND (1 to 3) of a count_at_kind, numeric (NaN unknown) or a 1-by-3
%cell ([] unknown); NaN when it is not a finite number.
v = NaN;
if ~(isnumeric(kind) && isscalar(kind) && any(kind == 1:3)) || numel(ck) ~= 3
    return
end
if iscell(ck)
    e = ck{kind};
else
    e = ck(kind);
end
if isnumeric(e) && isscalar(e) && isfinite(e)
    v = double(e);
end
end

function w = local_mark_words(M,passed)
%The count in words (ruling 3 of unit 10c round 2): "3 reported quantities at
%this selection have their mean marked not certified (tail k): 1 variance
%component, 2 participant SEMs (exported participant table)". In a run that
%did not pass, nothing is called certified (ruling 1): "in addition, the means
%of 3 reported quantities at this selection crossed the tail-k rule: ...".
if ~(isnumeric(M.n) && isscalar(M.n) && isfinite(M.n))
    if passed
        w = 'the number of reported quantities with mean not certified is not recorded';
    else
        w = ['in addition, the number of reported quantities whose means crossed the ' ...
            'tail-k rule is not recorded'];
    end
    return
end
if M.n == 1
    nq = '1 reported quantity';
else
    nq = sprintf('%d reported quantities',M.n);
end
if passed
    if M.n == 1
        verb = 'has its';
    else
        verb = 'have their';
    end
    w = sprintf('%s %s %s mean marked not certified (tail k): %s',nq,M.where,verb, ...
        local_breakdown(M));
else
    w = sprintf('in addition, the means of %s %s crossed the tail-k rule: %s',nq,M.where, ...
        local_breakdown(M));
end
end

function t = local_breakdown(M)
%"1 variance component, 2 participant SEMs (exported participant table)"
items = {};
if M.nvar > 0 || M.npart == 0
    items{end+1} = local_n_words(M.nvar,'variance component','variance components');
end
if M.npart > 0
    items{end+1} = [local_n_words(M.npart,'participant SEM','participant SEMs') ...
        ' (exported participant table)'];
end
t = strjoin(items,', ');
end

function t = local_n_words(n,one,many)
if n == 1
    t = ['1 ' one];
else
    t = sprintf('%d %s',n,many);
end
end

function [mark,ktext] = local_mark_text(kind,k,P)
%The words of one marked mean: why it is marked, and its k.
if strcmp(kind,'khat_unavailable')
    mark = 'k not estimable';
    ktext = 'k not estimable';
else
    mark = ['k at or above ' local_khat_max(P)];
    if isnumeric(k) && isscalar(k) && isfinite(k)
        ktext = sprintf('k = %.3g',k);
    else
        ktext = 'k not recorded';
    end
end
end

function t = local_khat_max(P)
%The policy's tail-k maximum, as text (never typed here).
t = 'the policy maximum';
try
    t = sprintf('%g',P.gate.positive.khat_max);
catch
    %left as words
end
end

function w = local_quantity_name_words(nm)
%A gate quantity name in words: 'varcomp.<symbol>' is "variance component
%<symbol>"; 'participant.<kind>.<id>.<q>' is "participant <id>, <q in
%words> (<kind in words>)". The id may hold dots: q follows the last dot.
w = nm;
kinds = {'CE','equivalence'; 'CS','stability'; 'CES','equivalence and stability'};
qs = {'G','generalizability coefficient'; 'D','dependability coefficient'; ...
    'ICCg','ICC (relative error)'; 'ICCd','ICC (absolute error)'; ...
    'SEMg','relative-error SEM'; 'SEMd','absolute-error SEM'};
if strncmp(nm,'varcomp.',numel('varcomp.'))
    w = ['variance component ' nm(numel('varcomp.') + 1:end)];
elseif strncmp(nm,'participant.',numel('participant.'))
    rest = nm(numel('participant.') + 1:end);
    d1 = find(rest == '.',1,'first');
    d2 = find(rest == '.',1,'last');
    if isempty(d1) || d2 <= d1
        return
    end
    kt = rest(1:d1 - 1);
    idstr = rest(d1 + 1:d2 - 1);
    q = rest(d2 + 1:end);
    k = find(strcmp(kinds(:,1),kt),1);
    m = find(strcmp(qs(:,1),q),1);
    if isempty(k) || isempty(m)
        return
    end
    w = sprintf('participant %s, %s (%s)',idstr,qs{m,2},kinds{k,2});
end
end

function L = local_marked_lines(marked,entries,mode,is16,why)
%The details lines of the marked means, apart from the failed quantities,
%over every coefficient kind the gate covered, with the count by kind. MODE
%'qualified', 'unqualified' (the gate met, the run not qualified, for the
%reasons WHY in words; round 4, Major 2), 'unknown' (the gate met, the
%qualification not established; finding 8), 'gate_not_met' or 'earlier' (the
%verdict was recorded under earlier summary code). Only a qualified run
%calls an interval certified (ruling 1, round 2).
L = cell(0,1);
if isempty(marked)
    return
end
switch mode
    case 'unknown'
        %(second review of 999267d, finding 8) no claim about the intervals
        L{end+1,1} = sprintf(['Quantities whose means crossed the tail-k rule (%d over every ' ...
            'coefficient kind; the gate was met, but whether the fit is qualified at this ' ...
            'selection was not established):'],size(marked,1));
    case 'unqualified'
        L{end+1,1} = sprintf(['Quantities whose means crossed the tail-k rule (%d over every ' ...
            'coefficient kind; the gate was met, but the fit is not qualified (%s), so none ' ...
            'of its quantities is certified):'],size(marked,1),why);
    case 'qualified'
        L{end+1,1} = sprintf(['Quantities with mean not certified (%d over every coefficient ' ...
            'kind; each passed every other criterion; its interval is certified by its own ' ...
            'rule, its posterior mean is not):'],size(marked,1));
    case 'earlier'
        L{end+1,1} = sprintf(['Quantities whose means crossed the tail-k rule, as the stored ' ...
            'gate record lists them (%d over every coefficient kind; recorded at fit time under ' ...
            'earlier summary code, not re-established):'],size(marked,1));
    otherwise
        L{end+1,1} = sprintf(['Quantities whose means crossed the tail-k rule (%d over every ' ...
            'coefficient kind; the fit did not meet the gate, so none of its quantities is ' ...
            'certified):'],size(marked,1));
end
for k = 1:size(marked,1)
    L{end+1,1} = sprintf('  stratum %s: %s (%s)',marked{k,1},marked{k,2},marked{k,4}); %#ok<AGROW>
end
if is16
    M = local_counts_at(entries,0,[],'');
    L{end+1,1} = sprintf(['By coefficient kind: %s; participant SEMs at equivalence: %d, ' ...
        'at stability: %d, at equivalence and stability: %d. The count shown with a table ' ...
        'is that of its coefficient kind.'], ...
        local_n_words(M.nvar,'variance component (every kind)','variance components (every kind)'), ...
        M.nkind(1),M.nkind(2),M.nkind(3));
end
end

function own = local_add_own(own,more)
%Add the counts of MORE to OWN, code by code, keeping the order of first use.
for k = 1:numel(more)
    hit = find(strcmp({own.code},more(k).code),1);
    if isempty(hit)
        own(end+1) = more(k); %#ok<AGROW>
    else
        own(hit).n = own(hit).n + more(k).n;
    end
end
end

% =========================================================================
function txt = local_quantity_words(nq,nf,nu,own,crit,maxn)
%"4 quantities failed (R-hat: 3; tail ESS: 1)": the number of QUANTITIES
%that failed, then each criterion with the quantities it failed (and, in
%parentheses, those for which it was unavailable), then the own reasons; the
%first MAXN items, then "and N more". "0 failed" when none failed.
if nq == 0
    txt = '0 failed';
    return
end
items = {};
for k = 1:size(crit,1)
    if nf(k) == 0 && nu(k) == 0
        continue
    end
    if nu(k) == 0
        items{end+1} = sprintf('%s: %d',crit{k,2},nf(k)); %#ok<AGROW>
    else
        items{end+1} = sprintf('%s: %d (%d unavailable)',crit{k,2},nf(k) + nu(k),nu(k)); %#ok<AGROW>
    end
end
for k = 1:numel(own)
    items{end+1} = sprintf('%s: %d',local_code_words(own(k).code),own(k).n); %#ok<AGROW>
end
if numel(items) > maxn
    list = sprintf('%s; and %d more',strjoin(items(1:maxn),'; '),numel(items) - maxn);
else
    list = strjoin(items,'; ');
end
txt = sprintf('%d %s failed (%s)',nq,local_plural(nq),list);
end

function w = local_plural(n)
if n == 1
    w = 'quantity';
else
    w = 'quantities';
end
end

% =========================================================================
function [line,bad,cut] = local_sampler(S)
%The sampler criteria of one stratum (Part 1 of the gate), in words, each
%"met", "failed" or "unavailable": the three of every record, and the frozen-
%chain criterion when the record carries it (schema 2: c_frozen, with the
%longest run of identical log-density values in each chain and the cutoff the
%gate used, both read from the record). BAD lists the criteria that did not
%pass ('failed' or 'unavailable'), with their state; CUT is the cutoff (NaN
%when not recorded).
cut = local_get(S,'lp_frozen_run_min',NaN);
if ~(isnumeric(cut) && isscalar(cut) && isfinite(cut))
    cut = NaN;
end
if isfinite(cut)
    frozen = sprintf(['no run of %d or more identical log-density values in any ' ...
        'chain'],cut);
else
    frozen = ['no run of identical log-density values at or above the cutoff in any ' ...
        'chain (cutoff not recorded)'];
end
parts = {'c_divergent','no divergent transitions'; ...
    'c_treedepth','no iteration at the maximum tree depth'; ...
    'c_ebfmi','E-BFMI at or above the minimum in every chain'};
if isstruct(S) && isfield(S,'c_frozen')
    parts(end+1,:) = {'c_frozen',frozen};
end
words = cell(1,size(parts,1));
bad = cell(1,0);
for k = 1:size(parts,1)
    v = local_get(S,parts{k,1},'unavailable');
    if ~ischar(v)
        v = 'unavailable';
    end
    switch v
        case 'passed'
            w = 'met';
        case 'failed'
            w = 'failed';
            bad{end+1} = sprintf('%s (failed)',parts{k,2}); %#ok<AGROW>
        otherwise
            w = 'unavailable';
            bad{end+1} = sprintf('%s (unavailable)',parts{k,2}); %#ok<AGROW>
    end
    words{k} = sprintf('%s: %s',parts{k,2},w);
    if strcmp(parts{k,1},'c_frozen')
        runs = local_get(S,'lp_longest_repeat_run',[]);
        if isnumeric(runs) && ~isempty(runs)
            rtext = strjoin(arrayfun(@local_run_text,reshape(runs,1,[]), ...
                'UniformOutput',false),', ');
        else
            rtext = 'not recorded';
        end
        words{k} = sprintf('%s (longest run per chain: %s)',words{k},rtext);
    end
end
line = strjoin(words,'; ');
end

function t = local_shortest(x)
%The shortest decimal text that reads back as exactly X (at most 17
%significant digits, which round-trip any double).
t = sprintf('%.17g',x);
for p = 1:17
    c = sprintf('%.*g',p,x);
    if str2double(c) == x
        t = c;
        return
    end
end
end

function t = local_run_text(r)
if isfinite(r)
    t = sprintf('%d',r);
else
    t = 'not countable';
end
end

% =========================================================================
function [L,fitsword] = local_history(q,H,mode,cut)
%The refit history in words: how many fits were run, each fit's iteration
%counts and decision, and why the run stopped. From the history record when
%it is stored, else from the compact record. MODE ('current', 'earlier',
%'unattributed'; header) words a recorded pass so that "passed" appears only
%for a record that belongs to this result and this code.
L = {};
nfits = local_get(q,'n_fits',NaN);
attempts = local_get(H,'attempts',[]);
if isstruct(attempts) && ~isempty(attempts)
    nfits = numel(attempts);
end
decision = local_text(local_get(q,'final_decision',''));
reason = local_text(local_get(q,'final_decision_reason',''));
if isnumeric(nfits) && isscalar(nfits) && isfinite(nfits)
    if nfits == 1
        fitsword = '1 fit, not refitted';
    else
        fitsword = sprintf('%d fits (%d refits)',nfits,nfits - 1);
    end
    L{end+1,1} = sprintf('Refit history: %d fit(s) were run.',nfits);
else
    fitsword = 'number of fits not recorded';
    L{end+1,1} = 'Refit history: the number of fits is not recorded.';
end
if isstruct(attempts)
    for k = 1:numel(attempts)
        a = attempts(k);
        L{end+1,1} = sprintf('Fit %d: %s warmup + %s sampling iterations; gate %s; decision %s (%s).', ...
            k,local_count(local_get(a,'num_warmup',[])),local_count(local_get(a,'num_samples',[])), ...
            local_category_words(local_text(local_get(a,'gate_category','')),mode), ...
            local_or(local_text(local_get(a,'decision','')),'not recorded'), ...
            local_reason_words(local_text(local_get(a,'decision_reason','')),mode,cut)); %#ok<AGROW>
    end
end
if ~isempty(decision) || ~isempty(reason)
    stopped = sprintf('%s (%s)',local_or(decision,'not recorded'), ...
        local_reason_words(reason,mode,cut));
    L{end+1,1} = sprintf('The run stopped after its last fit: %s.',stopped);
    if strcmp(decision,'accept')
        fitsword = sprintf('%s; accepted (%s)',fitsword,local_reason_words(reason,mode,cut));
    else
        fitsword = sprintf('%s; stopped: %s',fitsword,local_reason_words(reason,mode,cut));
    end
end
end

function w = local_category_words(cat,mode)
%The gate category of one fit; a recorded 'passed' is worded as met at fit
%time unless the record belongs to this result and this code.
switch cat
    case 'failed_allowed',  w = 'failed (a refit may help)';
    case 'failed_never',    w = 'failed (not retried)';
    case 'failed_frozen',   w = 'failed (a frozen chain)';
    case 'unevaluable',     w = 'could not be evaluated';
    otherwise,              w = local_or(cat,'not recorded');
end
if strcmp(cat,'passed') && strcmp(mode,'marked')
    w = 'met';
elseif strcmp(cat,'passed') && ~strcmp(mode,'current')
    w = 'recorded at fit time as met';
end
end

function w = local_reason_words(code,mode,cut)
%Plain words for the decision reasons of psyrat_gamma_difftrt_postfit; an
%unknown code is shown as it is. CUT: the frozen-chain cutoff of the record.
if nargin < 2
    mode = 'current';
end
if nargin < 3
    cut = NaN;
end
switch code
    case 'gate_passed'
        switch mode
            case 'current',  w = 'the gate passed';
            case 'marked',   w = 'the gate was met';
            case 'earlier',  w = 'the gate was met at fit time under earlier summary code';
            otherwise,       w = 'recorded at fit time as met';
        end
    case 'refit_allowed_reasons',  w = 'refit for reasons the policy allows';
    case 'early_check_failed',     w = 'the early convergence check failed';
    case 'never_retried',          w = 'a failure that is never retried';
    case 'refit_limit_reached',    w = 'the refit limit was reached';
    case 'declined_by_user',       w = 'a refit was declined';
    case 'dialog_dismissed',       w = 'the refit dialog was dismissed';
    case 'frozen_chain'
        if isfinite(cut)
            w = sprintf(['a chain held a run of %d or more identical log-density values; ' ...
                'never refitted'],cut);
        else
            w = ['a chain held a run of identical log-density values at or above the ' ...
                'cutoff; never refitted'];
        end
    case 'early_check_unavailable'
        w = 'the early convergence check could not be assessed; never refitted';
    case 'stopped_as_recorded'
        w = 'stopped where the run it replays was stopped';
    case '',                       w = 'reason not recorded';
    otherwise,                     w = code;
end
end

% =========================================================================
function [isdefault,diffs] = local_selection(sel,REL,P)
%Whether the displayed selection is the default one the gate was evaluated
%at (header, "THE DISPLAYED SELECTION AND THE STORED VERDICT"). The default
%values are read from the policy; an empty occasion request and a request of
%one occasion are the same projection (psyrat_dynrel_summary resolves [] to
%one occasion for analyses 15/16). The surface target is resolved as the
%summary resolves it (psyrat_gamma_difftrt_target: the request, else the
%stored stamp, else population-marginal), and the default is
%population-marginal, as the resolver's local_is_default requires.
diffs = {};
if isempty(sel) || ~isstruct(sel) || ~isscalar(sel)
    sel = struct();
end
D = struct('CI',NaN,'obs',[],'nocc',[]);
if isstruct(P) && isfield(P,'default_selection')
    D = P.default_selection;
end
ci = local_get(sel,'CI',[]);
%The resolver's own comparison of the width (local_is_default: isequal),
%and the width printed with as many digits as it takes to tell it from the
%default (the viewer's cache keys distinguish widths exactly too).
if isnumeric(ci) && isscalar(ci) && isnumeric(D.CI) && isscalar(D.CI) && ...
        ~isequal(double(ci),double(D.CI))
    diffs{end+1} = sprintf('interval width %s',local_shortest(double(ci)));
end
obs = local_get(sel,'obs',[]);
if ~isequal(obs,D.obs) && ~isempty(obs)
    diffs{end+1} = sprintf('trials n'' %s',local_value_text(obs));
end
nocc = local_get(sel,'nocc',[]);
if ~isempty(nocc) && ~isequal(nocc,D.nocc) && ~isequal(nocc,1)
    diffs{end+1} = sprintf('occasions n'' %s',local_value_text(nocc));
end
request = local_get(sel,'surface_target','');
%A string scalar is a request like a character vector (psyrat_report accepts
%either and passes it on); it must not be discarded in favor of the stored
%target (external review, finding 2).
if isstring(request) && isscalar(request)
    request = char(request);
end
if ~ischar(request) && ~isempty(request)
    request = '<unreadable request>';  %refused by psyrat_gamma_difftrt_target below
end
try
    if isempty(request)
        target = psyrat_gamma_difftrt_target(REL);
    else
        target = psyrat_gamma_difftrt_target(REL,request);
    end
    if ~strcmp(target,'population_marginal')
        diffs{end+1} = sprintf('surface target %s',target);
    end
catch
    %an unreadable stamp: the target cannot be resolved, so no claim
    diffs{end+1} = 'surface target not resolvable';
end
isdefault = isempty(diffs);
end

% =========================================================================
% Small helpers
% =========================================================================
function w = local_label_status_words(label,status)
%The resolver's label and status in words (no raw codes reach the user).
switch label
    case 'supported',         lw = 'Supported';
    case 'experimental',      lw = 'Experimental';
    case 'development_only',  lw = 'Development-only';
    case '',                  lw = 'not recorded';
    otherwise,                lw = label;
end
switch status
    case 'validated_label',   sw = 'validated for this selection';
    case 'development_only',  sw = 'development only';
    case 'unqualified',       sw = 'not qualified at this selection';
    case 'not_applicable',    sw = 'not applicable';
    case '',                  sw = 'status not recorded';
    otherwise,                sw = status;
end
w = sprintf('%s (%s)',lw,sw);
end

function c = local_reason_list_words(c)
%Reason codes in words (local_code_words), each as 'code' or 'code:detail'.
for k = 1:numel(c)
    c{k} = local_code_words(c{k});
end
end

function w = local_code_words(code)
%REASON CODES in words (unit 10c round 4, minor). Every code of the policy's
%three lists (P.refit.allowed_reasons, P.refit.never_retried_reasons,
%P.gate.mean_not_certified_reasons; TestGammaDifftrtSensitivityDisplay
%enumerates them, so that a code added there without words fails a test),
%the run-level codes of psyrat_gamma_difftrt_finalize, and the selection
%reasons of the resolver. 'code:detail' gives the words and the detail in
%parentheses. A code with no words here prints a general phrase with the
%code in parentheses, never the bare code.
code = local_text(code);
if strcmp(code,'reason not recorded')
    w = code;     %local_counts' own words for a failure with no code
    return
end
[head,rest] = strtok(code,':');
detail = '';
if numel(rest) > 1
    detail = rest(2:end);
end
%Use the same table terminology on the viewer, reports and exports.
if strcmp(head,'label_entry_incomplete') && ~isempty(detail)
    if strcmp(detail,'text')
        detail = 'scope text';
    elseif strcmp(detail,'record')
        detail = 'validation record';
    elseif startsWith(detail,'region.')
        detail = ['tested bounds for ' strrep(detail(8:end),'_',' ')];
    end
    w = ['the label table is missing ' detail];
    return
elseif strcmp(head,'region_bound_malformed') && ~isempty(detail)
    w = ['invalid tested bounds for ' strrep(detail,'_',' ')];
    return
end
%The words map below also holds the resolver's provenance reasons, which
%the 'evaluated' entry prints when no gate record came back (review of
%79d0405: no reason prints without words); a whole 'code:detail' entry
%(label_table:development_only) is matched before its head.
words = { ...
    'rhat_high',                    'an R-hat above its maximum'; ...
    'ess_bulk_low',                 'a bulk ESS below its minimum'; ...
    'ess_tail_low',                 'a tail ESS below its minimum'; ...
    'ess_endpoint_low',             'an ESS at an interval endpoint below its minimum'; ...
    'mcse_abs_high',                'an absolute MCSE above its tolerance'; ...
    'mcse_rel_mean_high',           'an MCSE above its tolerance relative to the mean'; ...
    'mcse_rel_sd_high',             'an MCSE above its tolerance relative to the SD'; ...
    'divergent_transitions',        'divergent transitions'; ...
    'treedepth_saturated',          'iterations at the maximum tree depth'; ...
    'ebfmi_low',                    'an E-BFMI below its minimum'; ...
    'frozen_chain',                 'a frozen chain'; ...
    'sampler_diag_unavailable',     'sampler diagnostics unavailable'; ...
    'rhat_unavailable',             'R-hat unavailable'; ...
    'ess_bulk_unavailable',         'bulk ESS unavailable'; ...
    'ess_tail_unavailable',         'tail ESS unavailable'; ...
    'ess_endpoint_unavailable',     'the ESS at an interval endpoint unavailable'; ...
    'mcse_unavailable',             'MCSE unavailable'; ...
    'precision_unavailable',        'a precision diagnostic unavailable'; ...
    'nonfinite_draws',              'draws that are not finite'; ...
    'draws_unavailable',            'no draws'; ...
    'constant_chain',               'a constant chain'; ...
    'constant_not_in_contract',     'a constant the contract does not name'; ...
    'structural_constant_value_mismatch', 'a structural constant that differs from its contract value'; ...
    'structural_constant_value_unavailable', 'a structural constant whose value is unavailable'; ...
    'chain_order_unavailable',      'the chain order unavailable'; ...
    'legacy_no_capture',            'a result saved without what the gate reads'; ...
    'seam_not_ok',                  'a value that does not reproduce the printed number'; ...
    'gated_set_incomplete',         'an incomplete set of gated quantities'; ...
    'hyperparameter_row_mismatch',  'a hyperparameter row that does not match'; ...
    'class_unknown',                'a quantity of unknown class'; ...
    'building_block_error',         'an error in a building block of the gate'; ...
    'malformed_result',             'a malformed result'; ...
    'bad_selection',                'a selection the gate cannot evaluate'; ...
    'not_gamma_difftrt',            'not a Gamma analysis 15/16 result'; ...
    'policy_override',              'a policy changed for a test'; ...
    'seam_override',                'a test seam in use'; ...
    'khat_high',                    'a tail k at or above its maximum'; ...
    'khat_unavailable',             'a tail k that cannot be estimated'; ...
    'early_check_failed',           'the early convergence check failed'; ...
    'final_fit_category_not_passed', 'the final fit was not categorized as passed'; ...
    'analysis15_gate_not_passed',   'the analysis-15 gate was not met'; ...
    'finalize_error',               'an error while the qualification was stored'; ...
    'gate_not_evaluable',           'the gate could not be evaluated'; ...
    'gate_record_missing',          'no gate record'; ...
    'not_applicable',               'not applicable'; ...
    'gate_not_evaluated_for_selection', 'the gate was not evaluated for this selection'; ...
    'gate_not_passed_for_selection', 'the gate was not met for this selection'; ...
    'gate_unavailable',             'the gate could not be evaluated'; ...
    'label_binding_unavailable',    'the label could not be bound to this result''s gate inputs and stored records'; ...
    'summary_certificate_unavailable', 'the installed summary code could not be certified'; ...
    'summary_certificate_not_validated', 'the installed summary code is not a validated one'; ...
    'summary_at_fit_unavailable',   'the summary code recorded at fit time is not available'; ...
    'summary_changed_since_fit',    'the installed summary code differs from the code at fit time'; ...
    'fit_certificate_missing',      'the result holds no fit certificate'; ...
    'fit_certificate_schema_unsupported', 'the fit certificate is of an unsupported schema'; ...
    'fit_certificate_unavailable',  'the fit certificate is incomplete'; ...
    'fit_certificate_test_override', 'the fit certificate was made through a test seam'; ...
    'fit_certificate_not_validated', 'the fit certificate is not a validated one'; ...
    'fit_certificate_not_bound_to_these_draws', 'the fit certificate does not belong to these draws'; ...
    'installed_fit_side_not_validated', 'the installed fit code is not a validated one'; ...
    'label_table_fit_digest_missing', 'the label table names no validated fit certificate'; ...
    'label_table_fit_files_digest_missing', 'the label table names no validated fit code'; ...
    'label_table_summary_digest_missing', 'the label table names no validated summary code'; ...
    'label_table:development_only', 'the label table says Development-only'; ...
    'label_entry_incomplete',       'the label table entry is incomplete'; ...
    'label_precluded',              'a run-time condition precludes the label'; ...
    'label_preconditions_not_met',  'the run-time conditions of the label were not met'; ...
    'qualification_record_missing', 'the result holds no qualification record'; ...
    'stored_verdict_selection_unrecorded', 'the stored verdict does not record its selection'; ...
    'stored_verdict_selection_malformed', 'the stored verdict''s selection cannot be read'; ...
    'stored_verdict_not_default_selection', 'the stored verdict is not for the default selection'; ...
    'stored_verdict_gate_inputs_unrecorded', 'the stored verdict does not record the gate''s inputs'; ...
    'stored_verdict_gate_inputs_unreadable', 'the gate''s inputs could not be read'; ...
    'stored_verdict_gate_inputs_changed', 'the gate''s inputs changed since the fit'; ...
    'stored_verdict_gate_inputs_earlier_definition', 'the gate''s inputs were recorded under an earlier definition'};
k = find(strcmp(words(:,1),code),1);
if ~isempty(k)
    w = words{k,2};
    return
end
k = find(strcmp(words(:,1),head),1);
if isempty(k)
    w = sprintf('a reason without a description here (%s)',code);
    return
end
w = words{k,2};
if ~isempty(detail)
    w = sprintf('%s (%s)',w,detail);
end
end

function labels = local_labels(REL)
%Stratum labels, one per fitted stratum (REL.out.labels), as text.
labels = {};
out = local_get(REL,'out',[]);
v = local_get(out,'labels',[]);
if iscell(v) && ~isempty(v)
    labels = cellfun(@(x) char(string(x)),reshape(v,1,[]),'UniformOutput',false);
end
if isempty(labels)
    labels = {'1'};
end
end

function w = local_verdict_word(passed,mode)
%"passed" only for a record that belongs (MODE 'current'); a stored pass
%under earlier summary code is "met at fit time under earlier summary code".
if nargin < 2
    mode = 'current';
end
if passed && strcmp(mode,'current')
    w = 'passed';
elseif passed
    w = 'met at fit time under earlier summary code';
elseif strcmp(mode,'current')
    w = 'failed';
else
    w = 'failed at fit time under earlier summary code';
end
end

function txt = local_codes_text(codes)
%The run's reason codes, in words (local_code_words).
if isempty(codes)
    txt = 'no reason recorded';
else
    txt = strjoin(local_reason_list_words(reshape(codes,1,[])),', ');
end
end

function txt = local_count(v)
if (isnumeric(v) || islogical(v)) && isscalar(v) && isfinite(v)
    txt = sprintf('%d',round(double(v)));
else
    txt = 'unrecorded';
end
end

function txt = local_value_text(v)
if ischar(v)
    txt = v;
elseif isnumeric(v)
    txt = strjoin(arrayfun(@(x) sprintf('%g',x),v(:)','UniformOutput',false),'/');
else
    txt = 'set';
end
end

function s = local_or(s,default)
if isempty(s)
    s = default;
end
end

function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function c = local_cellstr(v)
c = cell(1,0);
if ischar(v) && ~isempty(v)
    c = {v};
elseif isstring(v)
    c = reshape(cellstr(v(:)'),1,[]);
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

function tf = local_is_gamma_difftrt(REL)
%Mirror of the condition of psyrat_gamma_difftrt_reported_draws and of the
%viewer's isgammanewdiff.
tf = isstruct(REL) && isscalar(REL) && isfield(REL,'analysis') && ...
    ischar(REL.analysis) && isfield(REL,'family') && ischar(REL.family) && ...
    strcmp(REL.family,'gamma') && isfield(REL,'gammascale') && ...
    isequal(REL.gammascale,2) && ...
    any(strcmp(REL.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
end

function id = local_id(err)
id = err.identifier;
if isempty(id)
    id = 'unidentified';
end
end
