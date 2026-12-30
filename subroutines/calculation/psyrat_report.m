function report = psyrat_report(psyrat_data, varargin)
%Assemble a headless, render-free report of a reliability analysis.
%
%report = psyrat_report(psyrat_data)
%report = psyrat_report(psyrat_data, 'outdir', dir, 'format', '.xlsx')
%
%psyrat_report is the scripted/batch counterpart of the GUI results viewer. It
%does NOT recompute: the variance-component estimation (psyrat_computevarcomp)
%and the D-study summary (psyrat_relsummary) are the compute layer, and this
%function only assembles their results into return tables and, optionally,
%writes them to disk -- with no figures and no save dialogs. A typical headless
%workflow is therefore two clean steps:
%
%   [psyrat_data, ~] = psyrat_relsummary('psyrat_data', psyrat_data, ...);
%   report = psyrat_report(psyrat_data, 'outdir', '/path/to/out');
%
%Each exported table carries a provenance header (seed, engine, priors,
%convergence; see psyrat_provenance_lines) so a saved table can be interpreted
%on its own.
%
%Input
% psyrat_data - toolbox data structure AFTER psyrat_relsummary has populated
%   psyrat_data.relsummary. psyrat_data.rel.analysis selects which tables apply.
%
%Name/Value options
% 'outdir' - directory to write the tables into (default '': return only, no
%   files written).
% 'format' - '.xlsx' (default) or '.csv'; the export file format.
% 'CI'     - credible-interval width in (0,1). Governs every interval THIS
%   function computes from the posterior draws: the data-splits and
%   dynamic-reliability coefficients, the one-facet / test-retest
%   reliability-vs-n curves (.curve, and .diffcurve for trt_diff), and (G52)
%   both difference-of-differences tables (.dod_observed/.dod_varcomp). It
%   does NOT reach the .cutoff/.overall/.variance/.sscoeffs tables, whose
%   intervals were fixed at relsummary time (psyrat_data.relsummary.ciperc).
%   DEFAULT (G41): the width the summary was built at
%   (psyrat_data.relsummary.ciperc) when one is recorded, so a plain call
%   writes one width into every table of an export; .95 otherwise. The shared
%   provenance header records that stored width ("Credible interval: NN%");
%   the summary-free families (DoD, splits, dynrel) instead get a
%   "Credible interval" header line recording the width this report applied
%   (G52). An explicit 'CI' still wins, and when it differs from a stored
%   width the export header gains a note saying which intervals carry which
%   width (on the sserr family, whose report computes no CI-governed table,
%   the note says the option did not apply). An explicit EMPTY ('CI',[]) is
%   treated as unset and takes the default -- before G41 an empty propagated
%   into the quantile calls and hard-errored downstream. An explicit NaN
%   errors in the coefficient kernels on the summary-free families rather
%   than being disclosed as a mismatch (there is no stored width to
%   mismatch against).
% 'marginal' - dynamic-reliability only: 0 (default) typical-person surface
%   (delta_p = 0), 1 population-average (lognormal). Forced to 0 (with a warning
%   from psyrat_dynrel_summary) for the difference variants and for every gamma
%   run (where it never selected anything).
% 'surface_target' - gamma non-difference dynamic designs (11/26/14/27, Q9)
%   and gamma location-scale dynamic differences (15/16): [] (default) the population-marginal primary, or 'typical_person'
%   for the zero-person-effects companion. Any other value, or any value on a
%   design it does not apply to, errors in psyrat_dynrel_summary. It never
%   changes the per-participant table. For 15/16 the typical companion keeps
%   population mean components and sets only person log-SD effects to zero.
%   New 15/16 trial-count overrides are available through psyrat_dynrel_summary;
%   this report uses the stored per-event reference counts.
% 'reltype'  - dynamic-reliability two-facet variants only: 1/2/3 coefficient of
%   equivalence / stability / both-random (default 3). Inert otherwise.
% 'nocc'     - dynamic-reliability two-facet variants: occasion n' ([] -> 1;
%   or 'observed'). For case24 splits, []/'observed' uses available occasions;
%   a numeric count requests a balanced reference-design projection.
% 'obs'      - Gamma 17/18 matched pairs or nonparallel split count. Case24
%   labels any numeric obs/nocc as a balanced projection; blank uses observed
%   available-occasion scores with participant-averaged universe/error variances.
%   A non-empty 'obs' on any other result (one-facet, test-retest,
%   subject-level, parallel data-splits, difference-of-differences, or
%   other dynamic-reliability) is an error ('psyrat_report:obsNotUsed'), because
%   this function does not use it there; an empty [] is accepted everywhere.
%   For one-facet and test-retest results the tables come from the stored
%   summary, and the .curve table gives the per-condition coefficient by
%   number of trials up to 'ntrials' (.diffcurve holds the difference-score
%   curve for a two-facet difference result). For difference-of-differences and dynamic-reliability
%   results, call psyrat_dod_varcompt or psyrat_dynrel_summary, which take
%   'obs', to evaluate other trial counts.
% 'ngrid'    - dynamic-reliability only: grid points per dimension axis for the
%   reliability surface (default 25).
% 'ntrials'  - one-facet / test-retest families only: the maximum trial count for
%   the reliability-vs-n curve (default 50, matching the GUI plot default). The
%   curve is tabulated over n = 1..ntrials.
%
%Output
% report - struct with fields:
%   .analysis    - the resolved figure-layer analysis type ('sing'/'sing_diff'/
%                  'trt'/'trt_diff'/'sserr'/'dod'/'splits'/'dynrel').
%   .rel_analysis- the underlying psyrat_data.rel.analysis value.
%   .tables      - struct of returned MATLAB tables (e.g. .cutoff, .overall, and
%                  .curve [reliability vs n trials] for the one-facet/test-retest
%                  families; .diffcurve [difference-score reliability vs n trials]
%                  additionally for the two-facet difference design 'trt_diff';
%                  .variance/.sscoeffs for the subject-level (sserr)
%                  family, plus .sscoeffs_diff [per-participant difference
%                  rows, see psyrat_sscoeffs_diff_table] for ic_diff_sserrvar;
%                  .coefficients/.varcomp for the data-splits family;
%                  .surface/.varcomp[/.ssrel] for the dynamic-reliability family).
%                  Gamma analyses 14, 25 and 27 withhold the averages of variances,
%                  SDs and SEMs (psyrat_gamma_trt_mean_notice): .varcomp, .ssrel and
%                  .sscoeffs hold NaN there, .variance holds text with the interval,
%                  and the files read 'Withheld'.
%   .d_occasion_notes - structure keyed by table name. Each entry explains
%                  prior sensitivity for a displayed absolute coefficient
%                  that includes between-occasion variance.
%   .provenance  - the provenance header lines (cell of char).
%   .gbias_note  - (data-splits only) the relative-coefficient interpretation,
%                  also written into the header of the exported splits tables.
%   .design_note / .splits_design - case24 score/model explanation and full
%                  per-stratum incidence and projection metadata.
%   .retention_note - distinguishes retained summaries from full-sample references.
%   .estimand_note - (dynamic-reliability only) the surface estimand (typical
%                  person vs population average; plus reltype/occasion n' for the
%                  two-facet variants), also written into each exported header.
%                  For the gamma non-difference designs it is the explicit
%                  target caption (psyrat_gamma_target_lines, joined by ' | ').
%   .gamma_target - (dynamic-reliability only) the explicit Q9/Q8 target
%                  contract from psyrat_dynrel_summary for the gamma
%                  non-difference designs; [] otherwise.
%   .gamma_difftrt_target - present only for Gamma 15/16: their separate
%                  versioned surface/subject/count target and maturity contract.
%   .tables.sensitivity, .sensitivity_note - present only for Gamma 15/16:
%                  the prior-sensitivity rows of the occasion-SD prior (seven
%                  prior rows of fifteen cells per stratum, read from the
%                  stored record at this report's 'CI', 'nocc' and
%                  'surface_target'; psyrat_gamma_difftrt_sensitivity_rows),
%                  and the header lines of that file (status, selection,
%                  fitted occasion count, fit qualification, reason legend).
%                  Written as <base>_sensitivity; the other files are
%                  unchanged.
%   .fit_qualification_note - Gamma 15/16 only: whether the fit passed the
%       stricter check of these analyses, as written into the file headers;
%       absent when that check was evaluated for this report, which puts its
%       own line into .provenance
%   .mean_not_certified_note - Gamma 15/16 only, and only when the gate did
%                  not certify the posterior mean of a displayed quantity at
%                  this report's selection (owner ruling 1 of 2026-11-20):
%                  per marked table (varcomp, ssrel) the header line naming
%                  those quantities; the table gains a note column
%                  (psyrat_gamma_difftrt_mark_table). Absent otherwise, and
%                  then every file is as before.
%   .quadrature_note - (gamma analyses 19 and 20 only, and only when a count is
%                  above zero) draws whose residual covariance missed its tolerance
%   .curve_note  - (one-facet / test-retest only) the reliability-vs-n curve
%                  coefficient label, also written into each exported header. That
%                  curve is PER-CONDITION on every analysis, the difference designs
%                  included, and the note says so.
%   .diffcurve_note - ('trt_diff' only) the difference-score curve's coefficient
%                  label plus its estimand caveat: the curve is drawn at equal
%                  trial counts in both conditions, while the overall table's
%                  difference score uses the observed per-condition counts, so the
%                  two coincide only when those counts are equal. Also written
%                  into each exported header.
%   .sscoeff_note- (subject-level sserr only) the per-subject coefficient label
%                  (dependability vs generalizability), also written into each
%                  exported header.
%   .sscoeffs_diff_note - (ic_diff_sserrvar only) the notes that say what the
%                  difference rows are, plus an empty-status line for any group
%                  whose stored difference table has zero rows; written into
%                  the .sscoeffs_diff file's header only.
%   .cutoff_note - (one-facet / test-retest families only) explains projections and -1
%                  sentinel cells the .cutoff table can carry: a cutoff that
%                  could not be calculated (no trial count in the projected
%                  range reached the threshold) or one that extrapolates beyond
%                  original observed counts. Valid projected values are retained;
%                  legacy -1 values remain explicitly described. Empty for a clean run;
%                  also written into each exported header. The GUI raises the
%                  same two conditions as dialogs (G1).
%   .gamma_difftrt_output_evidence - study design, G recovery and D limitation
%                  for stamped Gamma 15/16 results. Also printed in the
%                  provenance of every export. Fit qualification is separate.
%   .strata      - (dynamic-reliability only) the raw psyrat_dynrel_summary
%                  per-stratum struct (the unflattened G/D/ICC surface) for
%                  programmatic use.
%   .files       - cellstr of written file paths ({} when 'outdir' is unset).
%
%Coverage note: this supports the families whose results are render-free: the
%one-facet / test-retest table builders ('gui',0) (sing, sing_diff, trt,
%trt_diff; cutoff + overall tables plus the reliability-vs-n curve tabulated from
%the calc layer -- psyrat_rel_sing / psyrat_rel_trt -- the headless analog of the
%GUI trials plot), the subject-level error-variance family (ic_sserrvar,
%trt_sserrvar, ic_diff_sserrvar; the group-level SD/SEM/ICC table via the
%render-free psyrat_variancet plus the per-subject coefficients flattened into
%one long table), difference-of-differences (ic_dodiff; per-group observed +
%variance-component tables), the nonparallel data-splits family (ic_splits,
%trt_splits; per-stratum coefficients + variance components via
%psyrat_splits_summary), and the dynamic-reliability family (ic_dynrel and its
%difference / two-facet / subject-level variants; flattened G(z)/D(z)/ICC
%surface + variance components [+ per-participant table for subject-level
%variants] via psyrat_dynrel_summary).

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.
%

% ---- options ---------------------------------------------------------------
local_check_options(varargin);
outdir = local_opt(varargin,'outdir','');
fmt    = local_opt(varargin,'format','.xlsx');
%G41: default the interval width to the one the relsummary was built at, so a
%plain psyrat_report call writes ONE width into every table of an export (the
%TestCiCoverageConsistency one-width rule). An explicit 'CI' still wins; when
%it differs from the stored width the header gains a disclosure note below.
%.95 remains the fallback for structs that carry no built summary (the
%splits/dynrel routes can arrive summary-free).
ciperc = local_opt(varargin,'CI',[]);
ciperc_stored = [];
if isfield(psyrat_data,'relsummary') && isfield(psyrat_data.relsummary,'ciperc') && ...
        isnumeric(psyrat_data.relsummary.ciperc) && ...
        isscalar(psyrat_data.relsummary.ciperc) && ~isnan(psyrat_data.relsummary.ciperc)
    ciperc_stored = psyrat_data.relsummary.ciperc;
end
if isempty(ciperc)
    if ~isempty(ciperc_stored)
        ciperc = ciperc_stored;
    else
        ciperc = .95;
    end
end
% Dynamic-reliability passthrough options (inert for the other families).
marginal = local_opt(varargin,'marginal',0);
% Q9: explicit gamma surface target ([] -> population-marginal primary;
% 'typical_person' -> companion). Validated by psyrat_dynrel_summary, which
% errors on any other value or on a design it does not apply to.
surface_target = local_opt(varargin,'surface_target',[]);
reltype  = local_opt(varargin,'reltype',3);
nocc     = local_opt(varargin,'nocc',[]);
obs      = local_opt(varargin,'obs',[]); % nonparallel split-count projection
ngrid    = local_opt(varargin,'ngrid',25);
% One-facet / test-retest reliability-vs-n curve upper bound (GUI plot default).
ntrials  = local_opt(varargin,'ntrials',50);
% Gamma 15/16 (unit 9b; external review u09, finding 4): evaluate the
% sampler and precision gate at this report's selection when the result's own
% label lacks nothing but a gate verdict there (about one to two minutes for
% an analysis-16 result). Off by default: a report never runs the gate unasked.
evaluate_gate = local_opt(varargin,'evaluate_gate',false);
if ~(islogical(evaluate_gate) && isscalar(evaluate_gate))
    error('psyrat_report:evaluateGate', ...
        '''evaluate_gate'' must be true or false (a logical scalar).');
end
if ~isempty(fmt) && fmt(1) ~= '.'
    fmt = ['.' fmt];
end

% ---- set up the report container -------------------------------------------
report = struct();
report.analysis = '';
report.rel_analysis = local_rel_analysis(psyrat_data);
report.tables = struct();
report.provenance = psyrat_provenance_lines(psyrat_data);
report.files = {};

%G41 disclosure flag: an explicit 'CI' differing from the width the summary
%was built at still puts two widths in one export (the stored-width tables
%cannot be recomputed here), so the header must say which intervals carry
%which width. The note TEXT is composed after the table dispatch below,
%because what it should honestly say depends on whether this family's
%report computes any CI-governed table at all (the sserr route computes
%none, so the original wording asserted intervals that did not exist --
%adversarial wave, 2026-08-29). NaN-safe on purpose: the gate is spelled
%~(<= tol) rather than (> tol) so an explicit 'CI',NaN counts as a
%mismatch and gets disclosed instead of silently defeating the comparison.
report.ci_note = '';
ci_mismatch = ~isempty(ciperc_stored) && ...
    ~(abs(ciperc - ciperc_stored) <= 1e-12);

% Carry forward any admissibility note the summary built. psyrat_relsummary
% attaches it, so a caller that ran the summary first (which this function
% requires anyway) gets it for free. Empty for a clean run.
if isfield(psyrat_data,'relsummary') && ...
        isfield(psyrat_data.relsummary,'admissibility_note')
    report.admissibility_note = psyrat_data.relsummary.admissibility_note;
end
if isfield(psyrat_data,'relsummary') && isfield(psyrat_data,'rel') && ...
        psyrat_gaussian9_origin(psyrat_data.rel)
    rebuilt = psyrat_admissibility_collect(psyrat_data.relsummary,true);
    if ~isempty(rebuilt)
        report.admissibility_note = rebuilt;
    end
end

% ---- refuse an 'obs' this report would ignore (G142) ------------------------
%Nonparallel splits and shared-shape Gamma 17/18 consume explicit counts.
%The difference-of-differences and other dynamic-reliability routes build their
%tables at the default counts and never read it, so before this check a call
%such as psyrat_report(pd,'obs',n) on those results returned default-count
%tables with no message. Owner ruling: refuse rather than forward, and name the
%public calls that do take counts. An explicit EMPTY 'obs' means "unset" and is
%accepted, matching how 'CI',[] is treated above.
%G152 widens the refusal to the one-facet and test-retest families ('sing',
%'trt'), which had the same silent no-op: their tables are read from the stored
%summary (psyrat_data.relsummary) and the reliability-versus-n curve, where one
%is built, takes its length from 'ntrials', so 'obs' reached nothing. Those two
%families also cover the subject-level results (ic_sserrvar, ic_diff_sserrvar, trt_sserrvar) and the
%PARALLEL data-splits results, which the engine stores under the plain labels
%'ic'/'trt' with rel.splits = 2 (psyrat_computevarcomp sets 'ic_splits' and
%'trt_splits' only for the nonparallel cases 23 and 24). So besides Gamma 17/18
%only the 'splits' family reads it, and rel.splits need not be read here.
%The unrecognized family ('') is left alone on purpose: it reaches the clearer
%"not yet covered" error in the dispatch below.
obs_family = psyrat_analysis_family(report.rel_analysis);
pairedGamma=any(strcmp(report.rel_analysis,{'ic_diff_dynrel_rescor','ic_diff_dynrel_trt_rescor'})) && ...
    isfield(psyrat_data.rel,'family') && strcmp(psyrat_data.rel.family,'gamma') && ...
    isfield(psyrat_data.rel,'out') && isfield(psyrat_data.rel.out,'rho_e');
if ~isempty(obs) && ~pairedGamma && any(strcmp(obs_family, {'dod','dynrel'}))
    % G142 wording, plus gamma analyses 17 and 18.
    error('psyrat_report:obsNotUsed', ...
        ['The ''obs'' option applies only to nonparallel data-splits results ' ...
        'and to gamma analyses 17 and 18. ' ...
        'psyrat_report does not use it for difference-of-differences or ' ...
        'other dynamic-reliability results, so the tables would be computed at the ' ...
        'default trial counts. To evaluate other trial counts, call ' ...
        'psyrat_dod_varcompt(''psyrat_data'',psyrat_data,''groupidx'',g,''map'',map,''obs'',[n1 n2 n3 n4]) ' ...
        'for a difference-of-differences result, or ' ...
        'psyrat_dynrel_summary(psyrat_data.rel,''obs'',n,...) for a ' ...
        'dynamic-reliability result. Remove ''obs'' from this call to get ' ...
        'the default-count report.']);
elseif ~isempty(obs) && any(strcmp(obs_family, {'sing','trt'}))
    % G152 wording. It points to the report's own curve table and not to the
    % formula functions: those need inputs this message cannot state safely
    % (the stored estimand's occasion count and coefficient type for
    % test-retest, the total within-person SD for one-facet, and different
    % functions again for difference scores).
    error('psyrat_report:obsNotUsed', ...
        ['The ''obs'' option applies only to nonparallel data-splits results ' ...
        'and to gamma analyses 17 and 18. ' ...
        'psyrat_report does not use it for one-facet, test-retest, or ' ...
        'subject-level results (parallel data-splits results included): their ' ...
        'tables are read from the stored summary (psyrat_data.relsummary). ' ...
        'For one-facet and test-retest results the report already tabulates ' ...
        'the per-condition coefficient by number of trials in ' ...
        'report.tables.curve, up to the ''ntrials'' option (a two-facet ' ...
        'difference result also has the difference-score curve in ' ...
        'report.tables.diffcurve); raise ''ntrials'' to extend those tables. ' ...
        'Remove ''obs'' from this call.']);
end

% ---- say which known options this design does not use (G157) -----------------
local_ignored_options(varargin,obs_family,report.rel_analysis);

% ---- dispatch by analysis family (render-free; 'gui',0) --------------------
switch psyrat_analysis_family(report.rel_analysis)
    case 'dod'
        % Difference-of-differences: the DoD table builders read rel directly
        % (no relsummary) and are render-free with 'gui',0.
        report.analysis = 'dod';
        [report.tables.dod_observed, report.tables.dod_varcomp, dod_adm_note] = ...
            local_dod_tables(psyrat_data, ciperc);
        % The DoD kernel's admissibility record has no relsummary to travel
        % through, so the carry-forward above cannot pick it up and a headless
        % DoD export had no way to learn a variance came out negative (RC-43).
        % Appended rather than assigned: a run that also produced a summary note
        % keeps it, and both reach the same header block below.
        if ~isempty(dod_adm_note)
            if isfield(report,'admissibility_note') && ...
                    ~isempty(report.admissibility_note)
                report.admissibility_note = sprintf('%s\n%s', ...
                    report.admissibility_note, dod_adm_note);
            else
                report.admissibility_note = dod_adm_note;
            end
        end
    case 'splits'
        % Nonparallel data-splits: psyrat_splits_summary reads REL.out directly
        % (no relsummary, like DoD) and is render-free. Assemble the same two
        % tables the splits viewer shows -- reliability coefficients and variance
        % components -- and surface the score/model interpretation.
        report.analysis = 'splits';
        [report.tables.coefficients, report.tables.varcomp, report.gbias_note, ...
            design_note, splits_design] = local_splits_tables(psyrat_data, ciperc, obs, nocc);
        if ~isempty(splits_design)
            report.design_note = design_note;
            report.splits_design = splits_design;
        end
    case 'dynrel'
        % Dynamic reliability (Rast & Clayson): psyrat_dynrel_summary reads
        % REL.out directly (no relsummary, like splits/DoD) and is render-free.
        % The G(z)/D(z) surface the GUI only plots is flattened into a table so
        % the headless report carries the reliability values; the variance
        % components and (subject-level variants only) the per-participant table
        % mirror the dynrel viewer's exports. psyrat_analysis_family is the
        % shared classifier (same accepted set as psyrat_dynrel_summary).
        report.analysis = 'dynrel';
        [report.tables.surface, report.tables.varcomp, ssrelTbl, ...
            report.estimand_note, report.strata, report.gamma_target, newGammaTarget, ...
            newGammaLabel] = ...
            local_dynrel_tables(psyrat_data, ciperc, marginal, reltype, nocc, ...
            ngrid, surface_target, obs);
        quadrature = psyrat_quadrature_line(report.strata);
        if ~isempty(quadrature), report.quadrature_note = quadrature{1}; end
        if ~isempty(newGammaTarget)
            report.gamma_difftrt_target = newGammaTarget;
            evidence = psyrat_gamma_difftrt_output_evidence(psyrat_data.rel);
            if ~isempty(evidence)
                report.gamma_difftrt_output_evidence = evidence;
            end
        end
        %Unit 9: the provenance lines carry the label of the summary this
        %report exports (one label per analysis in one export). Recomputed
        %only when that summary carries a label; otherwise unchanged. A
        %validated label is printed only while its gate inputs and the
        %installed summary code still hold: the report asks the resolver
        %('label_current') ONCE, below, and when the answer is no, both the
        %estimand note and the provenance lines omit that label.
        gdt_evaluated = '';
        %Unit 9b, round 2: the digest of the gate's inputs (values of the
        %per-draw fields included) is computed ONCE per report call for the
        %stored-record checks of the qualification and sensitivity display
        %below. The label form of the resolver, used by the evaluation on
        %request, ignores it and computes the record from the result itself
        %(second review of 999267d, finding 3).
        gdt_gi = [];
        if local_is_gamma_difftrt(psyrat_data.rel)
            try
                gdt_gi = psyrat_gamma_difftrt_certificate('gate_inputs',psyrat_data.rel);
            catch
                gdt_gi = [];
            end
        end
        if isstruct(newGammaLabel) && evaluate_gate
            oldGammaLabel = newGammaLabel;
            [newGammaLabel,gdt_evaluated] = local_gamma_difftrt_with_gate( ...
                psyrat_data.rel,newGammaLabel,gdt_gi);
            if ~isempty(gdt_evaluated) && isstruct(newGammaTarget)
                %The estimand note carries the same, freshly resolved label.
                %Only its LABEL PART (the lines of psyrat_gamma_difftrt_lines,
                %which local_dynrel_tables put first) is replaced; the suffix
                %local_dynrel_tables appends (coefficient, occasion n') stays
                %(unit 9b, round 2, Major 2). If the note does not begin with
                %the old label part, it is left as it was.
                try
                    perpart = ~isempty(ssrelTbl);
                    oldpart = strjoin(psyrat_gamma_difftrt_lines(struct( ...
                        'gamma_difftrt_target',newGammaTarget, ...
                        'gamma_difftrt_label',oldGammaLabel),perpart)',' | ');
                    newpart = strjoin(psyrat_gamma_difftrt_lines(struct( ...
                        'gamma_difftrt_target',newGammaTarget, ...
                        'gamma_difftrt_label',newGammaLabel),perpart)',' | ');
                    if startsWith(report.estimand_note,oldpart)
                        report.estimand_note = [newpart ...
                            report.estimand_note(numel(oldpart)+1:end)];
                    end
                catch
                    %keep the summary's note
                end
            end
        end
        %Code review of the solfix2 diff, M1: ONE question for this report.
        %When the label may not be printed any more, the estimand note's
        %label part is rebuilt without it (the suffix stays, as above),
        %and the provenance lines get
        %no label either, so no file of this report carries the old label.
        %Second review of 0ca2128, finding 5: the decision is taken ONCE and
        %handed to psyrat_provenance_lines ('label_current' option), which
        %then does not ask again: one hash per report, and the estimand note
        %and the provenance lines cannot disagree.
        gdt_decided = isstruct(newGammaLabel) && isstruct(newGammaTarget);
        gdt_lc = gdt_decided && local_gamma_difftrt_label_current(newGammaLabel,psyrat_data.rel);
        if gdt_decided && ~gdt_lc
            try
                perpart = ~isempty(ssrelTbl);
                oldpart = strjoin(psyrat_gamma_difftrt_lines(struct( ...
                    'gamma_difftrt_target',newGammaTarget, ...
                    'gamma_difftrt_label',newGammaLabel),perpart)',' | ');
                newpart = strjoin(psyrat_gamma_difftrt_lines(struct( ...
                    'gamma_difftrt_target',newGammaTarget, ...
                    'gamma_difftrt_label',[]),perpart)',' | ');
                if startsWith(report.estimand_note,oldpart)
                    report.estimand_note = [newpart ...
                        report.estimand_note(numel(oldpart)+1:end)];
                else
                    %a note that does not begin with the label part cannot
                    %be corrected in place, so use the current evidence lines
                    report.estimand_note = newpart;
                end
            catch
                report.estimand_note = 'Gamma dynamic two-facet difference. Fit qualification is unavailable for this result.';
            end
            newGammaLabel = [];
            %Third review of a4cf4c9, finding 5: the evaluated verdict goes
            %with its label, so its provenance line is dropped too; the
            %provenance and the sensitivity file (whose marks and header then
            %come from the stored record) speak from one decision.
            gdt_evaluated = '';
        end
        if isstruct(newGammaLabel) || ~isempty(gdt_evaluated)
            gdt_pdata = psyrat_data;
            if isstruct(newGammaLabel)
                gdt_pdata.gamma_difftrt_label = newGammaLabel;
            end
            if gdt_decided && isstruct(newGammaLabel)
                %(finding 5) the decision of this report, taken above
                report.provenance = psyrat_provenance_lines(gdt_pdata,'label_current',gdt_lc);
            else
                report.provenance = psyrat_provenance_lines(gdt_pdata);
            end
            if ~isempty(gdt_evaluated)
                report.provenance = [report.provenance; {gdt_evaluated}];
            end
        end
        if isfield(report.strata,'components')
            perGroup=cell(numel(report.strata),1);
            for j=1:numel(report.strata)
                st=report.strata(j);
                perGroup{j}=addvars(st.components,repmat(string(st.label),height(st.components),1), ...
                    'Before',1,'NewVariableNames','Stratum');
            end
            report.tables.components=vertcat(perGroup{:});
        end
        if ~isempty(ssrelTbl)
            report.tables.ssrel = ssrelTbl;
        end
        %Unit 10b, Gamma 15/16 only: the prior-sensitivity rows of every
        %stratum at this report's selection, read from the records stored
        %with the result (nothing is refitted or recomputed), written as one
        %more file, <base>_sensitivity. Every other design, and every file
        %this report already wrote, is unchanged.
        if local_is_gamma_difftrt(psyrat_data.rel)
            %Unit 10c: the means the gate did not certify at this selection,
            %marked in the variance and participant tables and named in their
            %headers (owner ruling 1 of 2026-11-20). Those files are unchanged
            %when none is marked.
            %Unit 10c with unit 9b round 2: ONE stored-record check per report
            %call, made from the gate-input record of this call (gdt_gi,
            %computed once above), shared by the marks and the sensitivity
            %header.
            [report.tables, gdt_marks, gdt_check, gdt_mnc, gdt_qual, gdt_runline] = local_gamma_difftrt_marks( ...
                psyrat_data.rel, report.tables, ciperc, nocc, surface_target, ...
                reltype, newGammaLabel, gdt_gi);
            if ~isempty(fieldnames(gdt_marks))
                report.mean_not_certified_note = gdt_marks;
            end
            %G184: a check evaluated for this report already has its line in
            %the provenance block
            if isempty(gdt_evaluated)
                report.fit_qualification_note = gdt_runline;
            end
            %Second review of 999267d, finding 9: the same marks reach the
            %sensitivity table, whose fitted-prior cells show the marked
            %posterior means of the occasion components again (a table with
            %no marked cell is written exactly as before)
            [report.tables.sensitivity, report.sensitivity_note] = ...
                local_gamma_difftrt_sensitivity(psyrat_data.rel, ciperc, nocc, ...
                surface_target, gdt_check, gdt_gi, gdt_mnc, gdt_qual);
        end
    otherwise
        % psyrat_analysis_family returned 'sing', 'trt', or '' (unrecognized).
        % A future dynrel/splits/dod variant not yet added to the classifier
        % also lands here (its family resolves to ''); relsummary is never
        % populated for those families, so guard with a clear "not yet covered"
        % error rather than letting it hit the relsummary check below and emit
        % the misleading "relsummary is not populated" message.
        famstr = lower(string(report.rel_analysis));
        if contains(famstr,"dynrel") || contains(famstr,"splits") || ...
                contains(famstr,"dodiff")
            error('psyrat_report:unsupported', ...
                ['Headless reporting is not yet available for analysis ''%s'' ', ...
                '(a recognized family variant not in the report dispatch list). ', ...
                'How to fix: use the GUI results viewer for this analysis, or add ', ...
                'this variant to the matching case in psyrat_report.'], ...
                report.rel_analysis);
        end
        % One-facet / test-retest families. These tables are derived from the
        % D-study summary, so relsummary must already be populated.
        if ~isstruct(psyrat_data) || ~isfield(psyrat_data,'relsummary') || ...
                isempty(psyrat_data.relsummary)
            error('psyrat_report:norelsummary', ...
                ['psyrat_data.relsummary is not populated. How to fix: run ', ...
                'psyrat_relsummary on the estimated data first (the GUI does ', ...
                'this when you open the results viewer), then call psyrat_report.']);
        end
        report.analysis = local_analysis_type(psyrat_data);
        switch report.analysis
            case {'sing','sing_diff','trt_diff'}
                report.tables.cutoff  = psyrat_depcutofft('psyrat_data',psyrat_data,'gui',0);
                report.tables.overall = psyrat_depoverallt('psyrat_data',psyrat_data,'gui',0);
                [report.tables.curve, report.curve_note] = ...
                    local_curve_table(psyrat_data, ciperc, ntrials);
                % RC-31. The two-facet difference design also exports a genuine
                % difference-score curve, the headless analog of
                % psyrat_trt_diffvtrialsplot. It is a SEPARATE table rather than
                % extra rows in the one above because it is stratified Group x n,
                % not Group x Event x n: a difference has no per-condition
                % stratification, so folding it in would need a pseudo-event and
                % would break the Event column for any consumer grouping on it.
                if strcmp(report.analysis,'trt_diff')
                    [report.tables.diffcurve, report.diffcurve_note] = ...
                        local_diffcurve_table(psyrat_data, ciperc, ntrials);
                end
            case 'trt'
                report.tables.cutoff  = psyrat_trt_relcutofft('psyrat_data',psyrat_data,'gui',0);
                report.tables.overall = psyrat_trt_reloverallt('psyrat_data',psyrat_data,'gui',0);
                [report.tables.curve, report.curve_note] = ...
                    local_curve_table(psyrat_data, ciperc, ntrials);
            case 'sserr'
                % Subject-level error-variance family. Two parts, matching the GUI
                % variance viewer: the group-level SD/SEM/ICC table (now render-free
                % via the C3 gui gate on psyrat_variancet) and the per-subject
                % coefficients flattened into one long table (a port of the
                % psyrat_savesscoeffs CSV loop). No reliability-vs-n curve here --
                % the GUI shows a per-subject plot for sserr, not a D-study
                % projection, and the per-subject table already carries those values.
                %
                % G107: the subject-level difference analysis adds a third table,
                % .sscoeffs_diff, with the per-participant DIFFERENCE rows (the
                % rows whose flag decides retention); .sscoeffs keeps the event
                % rows unchanged. Every group's stored difference table is
                % validated FIRST, before any table is built or any file is
                % written: a missing or malformed one raises an error naming the
                % group and how to rebuild the summary.
                isdiff = strcmp(report.rel_analysis,'ic_diff_sserrvar');
                if isdiff
                    [difftable, diffinfo] = psyrat_sscoeffs_diff_table(psyrat_data);
                end
                report.tables.variance = ...
                    psyrat_variancet('psyrat_data',psyrat_data,'gui',0);
                [report.tables.sscoeffs, report.sscoeff_note] = ...
                    local_sserr_table(psyrat_data);
                if isdiff
                    report.tables.sscoeffs_diff = difftable;
                    report.sscoeffs_diff_note = [diffinfo.notes, ...
                        diffinfo.emptyStatus(~cellfun(@isempty,diffinfo.emptyStatus))]';
                end
            otherwise
                error('psyrat_report:unsupported', ...
                    ['Headless reporting is not yet available for analysis ''%s''. ', ...
                    'How to fix: use the GUI results viewer for this analysis, or ', ...
                    'wait for the later headless-report increment that covers it.'], ...
                    report.rel_analysis);
        end
        %G1 (2026-09-05): explain the D-study's -1 sentinel cells for a headless
        %reader. The GUI raises "Cutoff not calculable" and "Extrapolation
        %beyond data" dialogs from relerr (psyrat_relfigures,
        %psyrat_criterionfigures); this route has no dialog and relerr is not
        %stored on psyrat_data, so the per-cell markers are read instead. Empty
        %for a clean run, so ordinary exports are unchanged.
        if any(strcmp(report.analysis, {'sing','sing_diff','trt','trt_diff'}))
            report.cutoff_note = local_cutoff_note(psyrat_data);
        end
end

% Keep the warning with the D estimate it describes. One report can
% contain a G event curve, a D contrast curve and a variance-only table.
report.d_occasion_notes = local_d_occasion_notes(psyrat_data,report,reltype);

%G41/G52 disclosure text, composed now that report.tables says what this
%family actually computed. When CI-governed tables exist, name both widths:
%.curve/.diffcurve sit beside intervals fixed at summary time, whereas the
%two DoD tables (CI-governed since G52) are the WHOLE export, so their
%wording differs. The splits/dynrel coefficient tables never reach here
%with a stored width on any shipped path, so they cannot mismatch. When no
%CI-governed table exists (the sserr route: ciperc reaches nothing there),
%say the option did not apply -- silence would hide that the explicit 'CI'
%was ignored, and the original wording asserted report-computed intervals
%that did not exist.
if ci_mismatch
    if isfield(report.tables, 'dod_observed') || ...
            isfield(report.tables, 'dod_varcomp')
        %only reachable on a hand-built struct (no shipped path attaches a
        %relsummary to a DoD rel), but if one arrives, tell the truth: G52
        %threads ciperc into BOTH DoD tables, so nothing in this export
        %keeps the stored width
        report.ci_note = sprintf(['Note: every interval in this report ' ...
            'uses %g%%, the ''CI'' option, not the %g%% width recorded ' ...
            'above.'], 100 * ciperc, 100 * ciperc_stored);
    elseif isfield(report.tables, 'curve') || isfield(report.tables, 'diffcurve')
        report.ci_note = sprintf(['Note: the reliability-vs-n curve ' ...
            'intervals in this report use %g%%, the ''CI'' option; ' ...
            'intervals fixed at summary time use the %g%% width recorded ' ...
            'above.'], 100 * ciperc, 100 * ciperc_stored);
    else
        report.ci_note = sprintf(['Note: the ''CI'' option (%g%%) does ' ...
            'not affect this family''s tables; all intervals use the ' ...
            '%g%% width recorded above.'], 100 * ciperc, 100 * ciperc_stored);
    end
end

%G52 disclosure: families with no built summary (DoD always; the splits and
%dynrel routes arrive summary-free) take their interval width from ciperc,
%but psyrat_provenance_lines records a width only from relsummary.ciperc --
%so their exports could not say which width their intervals use, breaking
%the one-width self-description doctrine (TestCiCoverageConsistency) the
%moment the width became user-settable. Record the width this report
%actually applied whenever it computed CI-governed tables and no stored
%width exists for the provenance line to record.
if isempty(ciperc_stored) && ...
        (isfield(report.tables, 'dod_observed') || ...
        isfield(report.tables, 'dod_varcomp') || ...
        strcmp(report.analysis, 'splits') || ...
        strcmp(report.analysis, 'dynrel'))
    report.ci_width_note = psyrat_interval_level(psyrat_data.rel,ciperc,true);
end

% Population labels are carried by the summary, independently of cutoff support.
report.retention_note = local_retention_note(psyrat_data);

% ---- write the tables, if requested ----------------------------------------
if ~isempty(outdir)
    if exist(outdir,'dir') ~= 7
        mkdir(outdir);
    end
    [base, base_is_default] = local_base(psyrat_data);
    % Analysis-specific caveats (when present) are appended to every exported
    % table header so a standalone CSV/XLSX records them: the data-splits
    % score/model interpretation and the dynamic-reliability surface
    % estimand. Concatenated (not grown in a loop) to keep checkcode clean.
    extralines = {};
    %the resolved-width line leads: it plays the role the provenance block's
    %"Credible interval" line plays for summary-carrying families (G52)
    if isfield(report,'ci_width_note') && ~isempty(report.ci_width_note)
        extralines = [extralines; {report.ci_width_note}];
    end
    if isfield(report,'gbias_note') && ~isempty(report.gbias_note)
        extralines = [extralines; {report.gbias_note}];
    end
    if isfield(report,'design_note') && ~isempty(report.design_note)
        extralines = [extralines; {report.design_note}];
    end
    if ~isempty(report.retention_note)
        extralines = [extralines; {report.retention_note}];
    end
    if isfield(report,'estimand_note') && ~isempty(report.estimand_note)
        extralines = [extralines; {report.estimand_note}];
    end
    if isfield(report,'quadrature_note')
        extralines = [extralines; {report.quadrature_note}];
    end
    if isfield(report,'curve_note') && ~isempty(report.curve_note)
        extralines = [extralines; {report.curve_note}];
    end
    if isfield(report,'diffcurve_note') && ~isempty(report.diffcurve_note)
        extralines = [extralines; {report.diffcurve_note}];
    end
    if isfield(report,'ci_note') && ~isempty(report.ci_note)
        extralines = [extralines; {report.ci_note}];
    end
    if isfield(report,'sscoeff_note') && ~isempty(report.sscoeff_note)
        extralines = [extralines; {report.sscoeff_note}];
    end
    meanNotice = psyrat_gamma_trt_mean_notice(psyrat_data.rel);
    % G1: the -1 sentinel explanation travels in the same header block, for the
    % same reason as the admissibility note below: a headless export has no
    % dialog, and a -1 in a cutoff cell needs its meaning next to it.
    if isfield(report,'cutoff_note') && ~isempty(report.cutoff_note)
        extralines = [extralines; {report.cutoff_note}];
    end
    % The admissibility note goes in the SAME header block, which is what makes
    % it reach a headless user at all: a console warning does not survive into
    % an exported file, and there is no dialog on this path. Empty for a clean
    % run, so ordinary exports are unchanged.
    if isfield(report,'admissibility_note') && ~isempty(report.admissibility_note)
        extralines = [extralines; {report.admissibility_note}];
    end
    fn = fieldnames(report.tables);
    % Resolve every target path first. When base fell back to the generic
    % 'psyrat_report' stem (proc.savename unset, the headless/batch path),
    % refuse to overwrite pre-existing files: a second run into the same outdir
    % would otherwise silently clobber the first with no warning. A run with an
    % explicit savename keeps overwriting on purpose (deliberate re-runs).
    fpaths = cell(numel(fn),1);
    for k = 1:numel(fn)
        fpaths{k} = fullfile(outdir, sprintf('%s_%s%s', base, fn{k}, fmt));
    end
    if base_is_default
        % isfile (not exist(...,'file')==2) so the check is strictly the literal
        % target path: exist resolves bare names against the MATLAB path, which
        % could spuriously flag a same-named file elsewhere when outdir is
        % relative and block a legitimate first write.
        clash = cellfun(@isfile, fpaths);
        if any(clash)
            hit = fpaths(clash);
            error('psyrat_report:overwrite', ...
                ['Refusing to overwrite an existing report file (%s). The tables ', ...
                'are named generically (''%s_*'') because psyrat_data.proc.savename ', ...
                'is not set, so a second run into the same outdir would silently ', ...
                'clobber the first. How to fix: set proc.savename, or write each ', ...
                'run to its own (empty) outdir.'], hit{1}, base);
        end
    end
    for k = 1:numel(fn)
        % G107: the difference table's notes (and any empty-group status) head
        % that file only, so the other tables' headers are unchanged
        tablelines = extralines;
        if strcmp(fn{k},'sscoeffs_diff') && isfield(report,'sscoeffs_diff_note')
            tablelines = [extralines; report.sscoeffs_diff_note];
        end
        % Unit 10b: likewise the prior-sensitivity lines head that file only
        if strcmp(fn{k},'sensitivity') && isfield(report,'sensitivity_note')
            tablelines = [extralines; report.sensitivity_note];
        end
        % G184: the other files of gamma 15/16 say whether the fit passed its
        % stricter check, as the sensitivity file does
        if isfield(report,'fit_qualification_note') && ~strcmp(fn{k},'sensitivity')
            tablelines{end+1,1} = report.fit_qualification_note;
        end
        % Unit 10c: the marked means of that table head its file only
        if isfield(report,'mean_not_certified_note') && ...
                isfield(report.mean_not_certified_note,fn{k})
            tablelines = [tablelines; report.mean_not_certified_note.(fn{k})];
        end
        if isfield(report.d_occasion_notes,fn{k})
            tablelines{end+1,1} = report.d_occasion_notes.(fn{k});
        end
        %only these tables hold variances, SDs or SEMs, whose averages gamma
        %analyses 14, 25 and 27 withhold; the others hold G, D and ICCs
        if ~isempty(meanNotice) && any(strcmp(fn{k},{'variance','sscoeffs','varcomp','ssrel'}))
            tablelines{end+1,1} = meanNotice;
        end
        head = local_table_header(psyrat_data, fn{k}, report.provenance, tablelines);
        psyrat_write_table(fpaths{k}, head, ...
            psyrat_gamma_withheld_text(psyrat_data.rel, report.tables.(fn{k})));
        report.files{end+1} = fpaths{k};
    end
end
end

%-------------------------------------------------------------------------
% Local helpers
%-------------------------------------------------------------------------
function notes = local_d_occasion_notes(pd,report,reltype)
notes = struct();
switch report.analysis
    case 'dynrel'
        note = psyrat_d_occasion_notice(pd.rel,reltype);
        if ~isempty(note)
            notes.surface = note;
            if isfield(report.tables,'ssrel')
                notes.ssrel = note;
            end
        end
        % The sensitivity table prints all three coefficient types even
        % when the selected surface conditions on the fitted occasions.
        if isfield(report.tables,'sensitivity')
            note = psyrat_d_occasion_notice(pd.rel,'all');
            if ~isempty(note); notes.sensitivity = note; end
        end
    case 'splits'
        note = psyrat_d_occasion_notice(pd.rel,'all');
        if ~isempty(note); notes.coefficients = note; end
    case {'trt','trt_diff'}
        fields = {'gcoeff'};
        if strcmp(report.analysis,'trt_diff'); fields{end+1} = 'diffgcoeff'; end
        note = psyrat_d_summary_notice(pd,fields);
        if ~isempty(note)
            notes.cutoff = note;
            notes.overall = note;
        end
        note = psyrat_d_summary_notice(pd,'gcoeff');
        if ~isempty(note); notes.curve = note; end
        if isfield(report.tables,'diffcurve')
            note = psyrat_d_summary_notice(pd,'diffgcoeff');
            if ~isempty(note); notes.diffcurve = note; end
        end
    case 'sserr'
        note = psyrat_d_summary_notice(pd,'gcoeff');
        if ~isempty(note)
            notes.sscoeffs = note;
            notes.variance = note;  % includes the selected single-observation ICC
        end
end
end

function [L,line] = local_gamma_difftrt_with_gate(rel,L,gi)
%Unit 9b (external review u09, finding 4): re-resolve the label WITH the
%gate, at the selection the summary resolved (L.selection), only when the
%label of the result's own analysis lacks nothing but a gate verdict at that
%selection (its first reason is 'gate_not_evaluated_for_selection', which
%the resolver sets only after every provenance check passed). The summary
%never evaluates the gate (the gate calls the summary); this is the outer
%entry point. LINE says that the verdict was evaluated at report time; ''
%when nothing was evaluated. Never throws: the summary's label stays.
line = '';
try
    own = 'analysis15';
    if strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt')
        own = 'analysis16';
    end
    A = L.(own);
    if ~(strcmp(A.status,'development_only') && ~isempty(A.reasons) && ...
            strcmp(A.reasons{1},'gate_not_evaluated_for_selection') && isstruct(L.selection))
        return
    end
    opts = [];
    if isstruct(gi)
        %now inert and harmless: the label form ignores gate_inputs (finding 3)
        opts = struct('gate_inputs',gi);
    end
    Lnew = psyrat_gamma_difftrt_qualification(rel,L.selection,opts);
    %Unit 10c: the words of the fresh gate record (marked means, the
    %frozen-stretch criterion) from psyrat_gamma_difftrt_gate_lines
    %('evaluated'), said to be evaluated at report time for this selection
    %and not stored with the result. The table marks and the estimand note
    %read the same record through Lnew.gate_record.
    Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,Lnew,L.selection,'report');
    line = Q.run_line;
    L = Lnew;
catch
    line = '';
end
end

function local_check_options(args)
%Refuse a name that psyrat_report does not read (G227), as psyrat_relsummary
%does (G132). Before, a misspelled name left the default in force.
known = {'outdir','format','CI','marginal','surface_target','reltype','nocc', ...
    'obs','ngrid','ntrials','evaluate_gate'};
if mod(numel(args),2)
    error('psyrat_report:unknownOption','Options must be given as name and value pairs.');
end
for i = 1:2:numel(args)
    a = args{i};
    istext = (ischar(a) && isrow(a)) || (isstring(a) && isscalar(a) && ~ismissing(a));
    if ~istext || ~any(strcmpi(a,known))
        if istext
            shown = ['''' char(a) ''''];
        else
            shown = ['of class ' class(a)];
        end
        error('psyrat_report:unknownOption', ...
            'Unknown option %s. psyrat_report reads: %s.',shown,strjoin(known,', '));
    end
end
end

function local_ignored_options(args,family,analysis)
%Name the options that were given but have no effect on this design (G157). A
%warning, not an error, so that one set of options can serve several designs.
switch family
    case 'dod'
        used = {};
    case 'splits'
        used = {};
        if strcmp(analysis,'trt_splits'); used = {'nocc'}; end
    case 'dynrel'
        used = {'marginal','ngrid'};   %psyrat_dynrel_summary speaks for marginal
        if contains(analysis,'_trt'); used = [used {'nocc','reltype'}]; end
    case {'sing','trt'}
        used = {};
        %the subject-level designs have no curve
        if ~contains(analysis,'sserrvar'); used = {'ntrials'}; end
    otherwise
        return
end
ignored = {};
for name = {'nocc','reltype','marginal','ngrid','ntrials'}
    v = local_opt(args,name{1},[]);
    if ~isempty(v) && ~any(strcmp(name{1},used)) && ~(strcmp(name{1},'marginal') && isequal(v,0))
        ignored{end+1} = ['''' name{1} '''']; %#ok<AGROW>
    end
end
if ~isempty(ignored)
    warning('psyrat_report:optionNotUsed', ...
        ['psyrat_report does not use %s for this design (analysis ''%s''); ' ...
        'the tables do not depend on it.'],strjoin(ignored,', '),char(analysis));
end
end

function v = local_opt(args,name,default)
%Return the value following the first occurrence of option NAME in a name/value
%varargin. Only odd (name) positions are scanned, so a VALUE that happens to
%equal an option keyword (e.g. an outdir literally named 'CI') cannot be
%mistaken for the flag and shift the value lookup by one.
v = default;
for i = 1:2:numel(args)-1
    a = args{i};
    if (ischar(a) || (isstring(a) && isscalar(a))) && strcmpi(name,a)
        v = args{i+1};
        return;
    end
end
end

function a = local_rel_analysis(psyrat_data)
if isfield(psyrat_data,'rel') && isstruct(psyrat_data.rel) && ...
        isfield(psyrat_data.rel,'analysis') && ~isempty(psyrat_data.rel.analysis)
    a = psyrat_data.rel.analysis;
else
    a = 'ic';
end
end

function analysis = local_analysis_type(psyrat_data)
%Map psyrat_data.rel.analysis to the figure-layer analysis string, mirroring
%the viewer routing (psyrat_startview_sing). Only the render-free families are
%resolved here; everything else falls through to '' and triggers the
%unsupported error in the caller.
a = local_rel_analysis(psyrat_data);
switch a
    case {'ic',''}
        analysis = 'sing';
    case 'ic_diff'
        analysis = 'sing_diff';
    case 'trt'
        analysis = 'trt';
    case 'trt_diff'
        analysis = 'trt_diff';
    case {'ic_sserrvar','trt_sserrvar','ic_diff_sserrvar'}
        analysis = 'sserr'; % subject-level error-variance family (C3)
    otherwise
        analysis = a; % unsupported in this increment; caller errors with it
end
end

function note = local_cutoff_note(psyrat_data)
%G88: valid projections retain their coefficients and explicit support flags.
%Older summaries used -1 for extrapolation; explain those without inventing a
%recoverable coefficient. The not-calculable sentinel remains distinct.
note = '';
if ~isfield(psyrat_data,'relsummary') || ~isstruct(psyrat_data.relsummary) || ...
        ~isfield(psyrat_data.relsummary,'group')
    return;
end
relsummary = psyrat_data.relsummary;
usplit = 1;
if isfield(psyrat_data,'rel') && isfield(psyrat_data.rel,'splits') && ...
        ~isempty(psyrat_data.rel.splits)
    usplit = psyrat_data.rel.splits;
end
L = psyrat_unitlabels(usplit);
relname = 'dependability';
if isfield(relsummary,'gcoeff_name') && strcmpi(relsummary.gcoeff_name,'gen')
    relname = 'generalizability';
end
[~,~,eventLabel,eventProblem] = psyrat_gaussian9_pair_label(psyrat_data);
if ~isempty(eventLabel)
    relname = lower(eventLabel);
end
notcalc = {};
extrap = {};
extrap_withheld = {};
legacy_extrap = {};
for gloc = 1:numel(relsummary.group)
    grp = relsummary.group(gloc);
    if isfield(grp,'event') && isstruct(grp.event)
        for eloc = 1:numel(grp.event)
            ev = grp.event(eloc);
            label = local_cutoff_cell_label(grp, ev);
            hascut = isfield(ev,'trlcutoff') && isnumeric(ev.trlcutoff) && ...
                isscalar(ev.trlcutoff);
            coef = [];
            if isfield(ev,'relcutoff') && isstruct(ev.relcutoff) && isfield(ev.relcutoff,'m')
                coef = ev.relcutoff.m;
            elseif isfield(ev,'rel') && isstruct(ev.rel) && isfield(ev.rel,'m')
                coef = ev.rel.m;
            end
            hascoef = isnumeric(coef) && isscalar(coef);
            if hascut && ev.trlcutoff == -1
                notcalc{end+1} = label; %#ok<AGROW>
            elseif hascut && ev.trlcutoff > 0 && isfield(ev,'cutoff_extrapolated') && ev.cutoff_extrapolated
                flag = sprintf('%s (cutoff %d)', label, ev.trlcutoff);
                if isempty(eventProblem)
                    extrap{end+1} = flag; %#ok<AGROW>
                else
                    extrap_withheld{end+1} = flag; %#ok<AGROW>
                end
            elseif hascut && hascoef && coef == -1 && ev.trlcutoff > 0
                legacy_extrap{end+1} = sprintf('%s (cutoff %d)', label, ev.trlcutoff); %#ok<AGROW>
            end
        end
    end
    if isfield(grp,'diffscore') && isstruct(grp.diffscore) && ...
            isfield(grp.diffscore,'trlcutoff') && isstruct(grp.diffscore.trlcutoff)
        dc = grp.diffscore.trlcutoff;
        label = local_cutoff_cell_label(grp,struct('name','diff score'));
        if isfield(dc,'ntrials') && isnumeric(dc.ntrials) && isscalar(dc.ntrials) && dc.ntrials == -1
            notcalc{end+1} = label; %#ok<AGROW>
        elseif isfield(dc,'cutoff_extrapolated') && dc.cutoff_extrapolated
            status = psyrat_gaussian9_pair_status(psyrat_data,gloc,true);
            if isempty(status)
                extrap{end+1} = label; %#ok<AGROW>
            else
                extrap_withheld{end+1} = label; %#ok<AGROW>
            end
        end
    end
end
parts = {};
if ~isempty(notcalc)
    ending = sprintf('); the affected %s and coefficient cells print -1.',lower(L.Cutoff));
    %a difference row without a cutoff does not print -1 as its coefficient
    nodiffcutoff = strcmpi(psyrat_data.rel.analysis,'ic_diff') && any(endsWith(notcalc,'diff score'));
    if nodiffcutoff && psyrat_gaussian9_origin(psyrat_data.rel)
        ending = sprintf(['). The affected %s cells show -1. The difference-score row ' ...
            'uses the observed reference where available.'],lower(L.Cutoff));
    elseif nodiffcutoff
        ending = sprintf(['); the affected %s and coefficient cells print -1, but the ' ...
            'difference-score row repeats the coefficient of the overall table.'],lower(L.Cutoff));
    end
    parts{end+1} = sprintf(['Note: %s cutoffs for adequate %s could not be ' ...
        'calculated for %s (data are too variable or there are not enough %s%s'], ...
        L.Unit, relname, strjoin(notcalc, ', '), L.units, ending);
end
if ~isempty(extrap)
    parts{end+1} = sprintf(['Note: the cutoff for %s is an extrapolation beyond the data, ' ...
        'judged against original observed counts before retention filtering. The valid ' ...
        'projected coefficient is retained and labeled; it is not a retained-sample estimate.'], ...
        strjoin(extrap, ', '));
end
if ~isempty(extrap_withheld)
    parts{end+1} = sprintf(['An extrapolation flag is recorded for %s. ' ...
        'The corresponding coefficient is withheld.'],strjoin(extrap_withheld, ', '));
end
if ~isempty(legacy_extrap)
    parts{end+1} = sprintf(['Note: the stored cutoff for %s is an extrapolation beyond the data; ' ...
        'legacy coefficient cells print -1. Recompute the summary from fitted draws ' ...
        'to recover the projected coefficient and original-support metadata.'],strjoin(legacy_extrap, ', '));
end
if ~isempty(parts)
    note = strjoin(parts, newline);
end
end

function note = local_retention_note(pd)
%Raw references remain available while ordinary empty-retention rows show dashes.
note = '';
if ~isfield(pd,'relsummary') || ~isfield(pd.relsummary,'group'); return; end
parts = {};
for g = 1:numel(pd.relsummary.group)
    grp = pd.relsummary.group(g);
    if ~isfield(grp,'event'); continue; end
    for e = 1:numel(grp.event)
        ev = grp.event(e);
        if ~isfield(ev,'summary_population'); continue; end
        label = local_cutoff_cell_label(grp,ev);
        if isfield(grp,'goodids') && isempty(grp.goodids)
            parts{end+1} = sprintf(['%s: no participants retained; ordinary retained-sample ' ...
                'summary cells show dashes. Raw values and full-sample reference provenance ' ...
                '(when available) are preserved in the summary.'],label); %#ok<AGROW>
        elseif strcmp(ev.summary_population,'full_sample_reference')
            parts{end+1} = sprintf('%s: its values in the overall table are a full-sample reference.',label); %#ok<AGROW>
        end
    end
    if isfield(grp,'diffscore') && isfield(grp.diffscore,'summary_population') && ...
            strcmp(grp.diffscore.summary_population,'full_sample_reference')
        cutoffrow = 'The cutoff table repeats it when no common cutoff was found.';
        if strcmpi(pd.rel.analysis,'trt_diff')
            cutoffrow = ['The cutoff table shows the coefficient at the two event cutoffs, ' ...
                'or this reference when either event has no cutoff.'];
        end
        parts{end+1} = sprintf('%s: the difference coefficient in the overall table is a full-sample reference. %s', ...
            local_cutoff_cell_label(grp,struct('name','diff score')),cutoffrow); %#ok<AGROW>
    end
end
if ~isempty(parts); note = strjoin(parts,newline); end
end

function label = local_cutoff_cell_label(grp, ev)
%Name a relsummary cell the way the cutoff tables label their rows: the group
%name, the event name, or 'group - event'; 'the measurement' when the run has
%neither (psyrat_relsummary names that lone event 'measure').
gname = '';
ename = '';
if isfield(grp,'name') && ischar(grp.name)
    gname = strtrim(grp.name);
end
if isfield(ev,'name') && ischar(ev.name) && ~strcmpi(ev.name,'measure')
    ename = strtrim(ev.name);
end
if isempty(gname) && isempty(ename)
    label = 'the measurement';
elseif isempty(ename)
    label = gname;
elseif isempty(gname)
    label = ename;
else
    label = [gname ' - ' ename];
end
end

function [base, isdefault] = local_base(psyrat_data)
%Filename stem for written tables: the saved .psyrat base when available, else
%the generic 'psyrat_report' default. isdefault flags the fallback so the writer
%can refuse to clobber existing generically-named files (see the write block).
base = 'psyrat_report';
isdefault = true;
if isfield(psyrat_data,'proc') && isstruct(psyrat_data.proc) && ...
        isfield(psyrat_data.proc,'savename') && ~isempty(psyrat_data.proc.savename)
    [~,base] = fileparts(psyrat_data.proc.savename);
    isdefault = false;
end
end

function [obsTbl, vcTbl, adm_note] = local_dod_tables(psyrat_data, ciperc)
%Build the difference-of-differences observed and variance-component tables for
%every group, render-free ('gui',0). The DoD builders require the contrast as
%numeric event indices, so the stored rel.dod_map (event NAMES) is converted to
%indices into rel.events. A 'Group' column is prepended so the per-group rows
%are identifiable in the combined table.
%G52: ciperc is threaded into both builders. They carry their own .95
%defaults, so before this an explicit 'CI' on psyrat_report's DoD route was
%silently ignored -- and with no relsummary there is no stored width, so
%neither the provenance line nor the mismatch note could disclose the drop.
%The honored width is now recorded in the export header by the caller's
%ci_width_note (the summary-free analog of the provenance block's
%"Credible interval" line), keeping the export self-describing.
rel = psyrat_data.rel;
if ~isfield(rel,'dod_map') || isempty(rel.dod_map)
    error('psyrat_report:dodmap', ...
        ['DoD reporting requires rel.dod_map (the four contrast events). ', ...
        'How to fix: re-run the difference-of-differences analysis, which ', ...
        'records the contrast map.']);
end
events = cellstr(string(rel.events(:)));
mapnames = cellstr(string(rel.dod_map(:)));
[tf, map] = ismember(mapnames, events);
if numel(map) ~= 4 || ~all(tf)
    error('psyrat_report:dodmap', ...
        'rel.dod_map must name four events present in rel.events.');
end
map = map(:)';

if isfield(rel,'groups') && ~isempty(rel.groups)
    groupnames = cellstr(string(rel.groups));
    groupnames = groupnames(:);
else
    groupnames = {'All'};
end

obsParts = cell(numel(groupnames),1);
vcParts  = cell(numel(groupnames),1);
admParts = cell(numel(groupnames),1);
for g = 1:numel(groupnames)
    ot = psyrat_dod_observedt('psyrat_data',psyrat_data,'groupidx',g,'map',map, ...
        'CI',ciperc,'gui',0);
    % psyrat_dod_varcompt defaults savefile=1 (its export callback), so pass
    % savefile=0 explicitly to get a pure render-free, dialog-free return.
    % Its second output is the admissibility record for this group (RC-43).
    % Only this one is taken, not psyrat_dod_observedt's: called without 'obs'
    % both builders resolve the same observed trial counts, so the two records
    % describe ONE evaluation and adding both would double the counts.
    [vt, admParts{g}] = psyrat_dod_varcompt('psyrat_data',psyrat_data, ...
        'groupidx',g,'map',map,'CI',ciperc, ...
        'gui',0,'savefile',0);
    obsParts{g} = addvars(ot, repmat(groupnames(g),height(ot),1), ...
        'Before', 1, 'NewVariableNames', 'Group');
    vcParts{g}  = addvars(vt, repmat(groupnames(g),height(vt),1), ...
        'Before', 1, 'NewVariableNames', 'Group');
end
obsTbl = vertcat(obsParts{:});
vcTbl  = vertcat(vcParts{:});

% One note for the whole report, with the counts summed across groups -- the
% aggregation psyrat_admissibility_collect performs for every other analysis
% family. Records from different groups are different evaluations, so these DO
% add. Empty for a clean run.
gaussian9 = psyrat_gaussian9_origin(rel);
adm_note = psyrat_admissibility_note([admParts{:}],gaussian9);
if gaussian9 && numel(groupnames) > 1
    negative = cellfun(@psyrat_admissibility_hasneg,admParts);
    if any(negative)
        adm_note = [adm_note newline 'Groups with a negative variance term: ' ...
            strjoin(groupnames(negative),', ') '.'];
    end
end
end

function [coefTbl, vcTbl, gbias_note, design_note, designs] = local_splits_tables(psyrat_data, ciperc, obs, nocc)
%Build the nonparallel data-splits coefficient and variance-component tables,
%render-free, at the observed score or explicit balanced reference projection.
%Split means do not identify a projection over item counts. psyrat_splits_summary is the compute layer; this only
%flattens its per-stratum summary into tables, mirroring the splits viewer's
%coefDisplay/concatVarcomp assembly (psyrat_startview_splits) so the headless
%output matches the GUI export.
rel = psyrat_data.rel;
summ = psyrat_splits_summary(rel, 'CI', ciperc, 'obs', obs, 'nocc', nocc);
gbias_note = summ.gbias_note;
design_note = ''; designs = [];
if isfield(summ,'design_note')
    design_note = summ.design_note;
    designs = [summ.strata.design];
end

% Unit label ('split' vs 'trial') for the n-per-person column, matching the
% viewer. Real splits results carry rel.splits (= 2/3); default to nonparallel
% here because this branch only runs for the data-splits analyses.
if isfield(rel,'splits') && ~isempty(rel.splits)
    L = psyrat_unitlabels(rel.splits);
else
    L = psyrat_unitlabels(3);
end

% ---- coefficients: one row per stratum x coefficient (shared builder) -------
% psyrat_splits_coef_rows is the single source of truth, also used by the splits
% viewer's coefDisplay. cell2table with makeValidName matches the viewer's
% saveCoef export exactly.
[data, cols] = psyrat_splits_coef_rows(summ, L);
coefTbl = cell2table(data,'VariableNames',matlab.lang.makeValidName(cols));

% ---- variance components: stack per-stratum tables (shared builder) ----------
% psyrat_splits_varcomp_concat is the single source of truth, also used by the
% splits viewer's concatVarcomp (stratum label + observed design columns).
vcTbl = psyrat_splits_varcomp_concat(summ);
end

function [surfaceTbl, vcTbl, ssrelTbl, estimand_note, strata, gamma_target, gamma_difftrt_target, ...
    gamma_difftrt_label] = ...
    local_dynrel_tables(psyrat_data, ciperc, marginal, reltype, nocc, ngrid, ...
    surface_target, obs)
%Build the dynamic-reliability tables, render-free, from psyrat_dynrel_summary
%(the compute layer, which reads REL.out directly -- no relsummary / D-study
%projection). Three outputs: the flattened G(z)/D(z)/ICC reliability surface (the
%headless analog of the GUI plot, which the viewer never tabulates), the stacked
%variance components (port of the dynrel viewer's concatVarcomp), and, for
%subject-level variants only, the per-participant table (port of concatSsrel; []
%otherwise). marginal/reltype/nocc/ngrid are passed straight through; they are
%inert for the variants that do not consume them (psyrat_dynrel_summary's
%contract). The varcomp/ssrel ports match what the viewer's save callbacks
%export (the raw concatenated tables), not the on-screen display subset.
rel = psyrat_data.rel;
%'surface_target' is forwarded only when set, so a Gaussian or difference
%run never receives an option the summary would (rightly) reject.
targetArg = {};
if ~isempty(surface_target)
    targetArg = {'surface_target',surface_target};
end
summ = psyrat_dynrel_summary(rel,'CI',ciperc,'marginal',marginal,'obs',obs,...
    'reltype',reltype,'nocc',nocc,'ngrid',ngrid,targetArg{:});
gamma_difftrt_target = [];
if isfield(summ,'gamma_difftrt_target')
    gamma_difftrt_target = summ.gamma_difftrt_target;
end
%Unit 9: the label the summary resolved at this report's selection ([] when
%it carries none).
gamma_difftrt_label = [];
if isfield(summ,'gamma_difftrt_label')
    gamma_difftrt_label = summ.gamma_difftrt_label;
end
strata = summ.strata;
%the explicit Q9/Q8 target contract ([] for every non-gamma-non-difference
%design), returned so a scripted caller can read the resolved target and
%subject scheme programmatically rather than parsing the note
if isfield(summ,'gamma_target')
    gamma_target = summ.gamma_target;
else
    gamma_target = [];
end

% ---- reliability surface: one row per grid point (shared builder) ----------
% psyrat_dynrel_surface_concat is also used by the dynrel viewer's save button.
surfaceTbl = psyrat_dynrel_surface_concat(summ);

% ---- variance components: stack per-stratum tables (shared builder) ----------
% psyrat_dynrel_varcomp_concat is the single source of truth, also used by the
% dynrel viewer's concatVarcomp (stratum label + observed trial count).
vcTbl = psyrat_dynrel_varcomp_concat(summ);

% ---- per-participant reliability: subject-level variants only (shared) -------
% psyrat_dynrel_ssrel_concat is the single source of truth, also used by the
% dynrel viewer's concatSsrel. It returns [] when no stratum has an ssrel_table
% (non-subject-level variants), so the caller omits the field below.
ssrelTbl = psyrat_dynrel_ssrel_concat(summ);

% ---- estimand note for the export header (mirrors the viewer) ---------------
%the nonconcurrent DoD estimand clauses apply in EVERY family (gamma
%location-scale and, since the 2026-08-20 owner ruling, Gaussian), so the DoD
%tests run BEFORE the family branch: a Gaussian DoD result (summ.isgamma
%false) would otherwise fall through to the generic typical-person line and
%silently drop the "reference curve only" and per-participant clauses. The
%wording is identical across families - the per-cell log residual SD
%conditioning statement is true for both, because the scale submodel is
%log-linked in both (development formula audit, section 26). The surfaces
%are the TYPICAL-PERSON estimand (all person effects at zero); presence-keyed
%on the dod_labels carrier. Mirrors psyrat_startview_dynrel.
isdodsum = isfield(summ,'dod_labels') && ~isempty(summ.dod_labels);
%B15 (2026-08-16): the DoD designs are identified by the ANALYSIS string,
%not by the labels carrier. A DoD result whose dod_labels is missing
%(damaged or pre-release stored file) must NOT fall through to a family
%branch's estimand sentence. Decline to assert an estimand instead,
%mirroring the string-keyed DEGRADED fallback in psyrat_provenance_lines.
%Mirrors psyrat_startview_dynrel.
isdodrun = any(strcmp(rel.analysis, ...
    {'ic_dodiff_dynrel_sserrvar','ic_dodiff_dynrel_sserrvar_trt'}));
if isdodsum
    estimand_note = ['Estimand: surface = typical person (all person '...
        'effects at zero); reference curve only - the per-participant '...
        'table is the primary output'];
    if ~isempty(ssrelTbl)
        estimand_note = [estimand_note ...
            '; per-participant table = conditional on each person''s own '...
            'per-cell log residual SDs, at their own dimension value(s)'];
    end
elseif isdodrun
    estimand_note = ['Estimand: cannot be determined from this stored '...
        'result - the dod_labels carrier is missing (damaged or '...
        'pre-release file); see the provenance lines for the '...
        'string-keyed disclosure'];
    if ~isempty(ssrelTbl)
        %same degraded arm as the surface clause: without the carrier the
        %per-participant sentence would otherwise claim a family branch's
        %conditional wording
        estimand_note = [estimand_note ...
            '; per-participant table = undetermined without the '...
            'dod_labels carrier'];
    end
elseif ~isempty(gamma_difftrt_target)
    estimand_note = strjoin(psyrat_gamma_difftrt_lines(summ,~isempty(ssrelTbl))',' | ');
elseif ~isempty(gamma_target)
    %gamma NON-difference designs (11/26/14/27): the explicit Q9/Q8 target
    %contract names the surface target (primary or companion), the
    %per-participant conditioning set and remainder scheme (a LEGACY unstamped
    %analysis-27 result is reported as such), and the count sources. Shared
    %writer with the viewer export header and the figure caption.
    estimand_note = strjoin(psyrat_gamma_target_lines(summ,~isempty(ssrelTbl))',' | ');
elseif isfield(summ,'ssrho')
    %Gamma analysis 21 (participant-specific residual correlation): what the
    %participant table and the component table hold, the score length, what is
    %unresolved and what is not reported, or that nothing is reported because a
    %stage failed. It must be tested BEFORE the generic gamma branch below, whose
    %surface and cut-copula sentences describe other designs. Shared writer with
    %the viewer export header and the figure caption.
    estimand_note = strjoin(psyrat_gamma_ssrho_lines(summ,'all')',' | ');
elseif isfield(summ,'isgamma') && summ.isgamma
    %Remaining gamma designs (two-event difference / copula): neither gamma
    %parameterization has a delta_p, so the Gaussian typical-person label
    %never applies: the surface is marginal over the person scale population,
    %and any per-participant table reported alongside it is the complementary
    %CONDITIONAL read-out.
    %
    %WHAT they marginalize and condition on DIFFERS, so the wording is branched.
    %Under gammascale = 1 there is no log-residual submodel at all and the person
    %quantity is the log-nu dispersion. Under gammascale = 2 there IS one, and the
    %per-participant table conditions on each person's own log residual SD; their
    %own log-mean does not enter it, because the residual is decoupled from the
    %mean there (psyrat_ssrel_dynrel_gamma_ls). Mirrors psyrat_startview_dynrel.
    isls = isfield(summ,'isgamma_ls') && summ.isgamma_ls;
    %G139: the CONCURRENT cut-copula designs (analyses 19 and 20) share this
    %branch with the nonconcurrent ones (12 and 13) but do not compute the same
    %thing. Their kernels (psyrat_rel_diffdynrel_gamma_ls and its trt twin)
    %average the variance terms over the person residual-SD heterogeneity, as
    %12/13 do, but add a cross-event residual covariance from the copula.
    %Since G150 (owner ruling of 2026-11-12) the copula part is the POPULATION
    %AVERAGE of the within-cell covariance over the person location effects,
    %the person scale effects and the other location effects
    %(psyrat_gamma_copula_rescov_popavg). Before that it was evaluated at the
    %typical person, and the note called the surface a mixed evaluation
    %point; that one-point value is now a kernel diagnostic only. The same
    %residual channel also carries the mean-surface interaction cross term,
    %which is a population quantity (psyrat_gamma_crosscov_rescor and its trt
    %twin). Only the observation part of the residual variance depends on the
    %person residual-SD heterogeneity; the residual variance also holds the
    %mean-surface interaction term (it is formed by subtraction in
    %psyrat_gamma_varcomps_ls), and the person and facet variances come from
    %the mean submodel.
    %The note still names what each term averages over, because the terms
    %average over different sets of effects. Keyed on the copula carrier, the
    %same presence test psyrat_dynrel_summary uses to fill summ.copula_labels
    %(REL.out.copula exists only on the cut-copula arms), never on the
    %location-scale flag alone. Labels only: no number changes here. Mirrors
    %psyrat_startview_dynrel.
    hascop = (isfield(summ,'copula_labels') && ~isempty(summ.copula_labels)) || ...
        (isfield(rel,'out') && isstruct(rel.out) && isfield(rel.out,'copula'));
    if isfield(rel.out,'rho_e') && strcmp(rel.analysis,'ic_diff_dynrel_trt_rescor')
        estimand_note = ['Development-only Gamma 18 assumes matched trial positions across events, participants and visits. Each event shares its shape at a given moderator value. ' ...
            'The pooled residual includes the three-way mean interaction and paired observation covariance. Raw means require verified fitted prior scales. Unverified means are blank or NaN.'];
    elseif isfield(rel.out,'rho_e') && strcmp(rel.analysis,'ic_diff_dynrel_rescor')
        estimand_note = ['Experimental Gamma 17 uses trial positions to match events. Raw variance and covariance intervals have no reported means. ' ...
            'Under the fitted priors, raw variance, covariance and residual SD means are unavailable.'];
    elseif isls && hascop
        estimand_note = ['Estimand: surface = population average (gamma '...
            'location-scale concurrent copula design). Residual variance: '...
            'observation part averaged over person residual-SD '...
            'heterogeneity, plus the mean-surface interaction term (a '...
            'population quantity). Person and '...
            'facet variances and their cross-event covariances: population '...
            'quantities from the mean submodel. Cross-event residual '...
            'covariance: copula part averaged over the person location '...
            'effects, the person scale effects and the other location '...
            'effects (the population average of the within-cell '...
            'covariance) plus the '...
            'mean-surface interaction cross term (a population quantity)'];
    elseif isls
        estimand_note = ['Estimand: surface = population average over person '...
            'residual-SD heterogeneity (gamma location-scale)'];
    else
        estimand_note = ['Estimand: surface = population average over person '...
            'dispersion (gamma estimand #2)'];
    end
    if ~isempty(ssrelTbl)
        if isls && hascop
            %concurrent per-participant calculators
            %(psyrat_ssrel_diffdynrel_rescor_gamma_ls and its trt twin) set
            %the copula covariance at each participant's OWN expected means
            %(their own log mean, averaged over the non-person facets) and own
            %residual SD (mu_ss and er_ss), so say so.
            estimand_note = [estimand_note ...
                '; per-participant table = conditional on each person''s own '...
                'log residual SD; cross-event residual covariance: copula '...
                'part at each person''s own expected means and own residual '...
                'SD plus the mean-surface interaction cross term (a '...
                'population quantity)'];
        elseif isls
            estimand_note = [estimand_note ...
                '; per-participant table = conditional on each person''s own '...
                'log residual SD'];
        else
            estimand_note = [estimand_note ...
                '; per-participant table = conditional on each person''s own '...
                'log-mean and log-nu'];
        end
    end
else
    estimand_note = psyrat_gaussian_dynrel_estimand(summ,~isempty(ssrelTbl),rel.analysis);
end
% Two-facet variants set strata(s).nocc; record the coefficient + occasion n'.
if ~isempty(strata) && ~isempty(strata(1).nocc)
    rtlabels = {'equivalence (occasion fixed)',...
        'stability (trial fixed)','equivalence and stability (both random)'};
    rt = reltype; if rt < 1 || rt > 3; rt = 3; end
    if isfield(summ,'gamma29')
        lines = psyrat_gamma29_lines(summ,'export');
        estimand_note = sprintf('%s. %s. %s',estimand_note,rtlabels{rt},strjoin(lines,' '));
    elseif numel(unique([strata.nocc])) > 1
        counts = arrayfun(@(st) sprintf('%s: %d',char(string(st.label)),st.nocc), ...
            strata,'UniformOutput',false);
        estimand_note = sprintf('%s; coefficient: %s; occasion n'' by stratum: %s', ...
            estimand_note,rtlabels{rt},strjoin(counts,', '));
    else
        estimand_note = sprintf('%s; coefficient: %s; occasion n''=%d',...
            estimand_note, rtlabels{rt}, strata(1).nocc);
    end
end
end

function tf = local_is_gamma_difftrt(rel)
%Unit 10b: a Gamma analysis 15/16 result (family gamma, gammascale 2, one of
%the two analysis names), the four-field test the viewer (isgammanewdiff) and
%psyrat_gamma_difftrt_sensitivity_table use.
tf = isstruct(rel) && isscalar(rel) && isfield(rel,'analysis') && ...
    ischar(rel.analysis) && isfield(rel,'family') && ischar(rel.family) && ...
    strcmp(rel.family,'gamma') && isfield(rel,'gammascale') && ...
    isequal(rel.gammascale,2) && ...
    any(strcmp(rel.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
end

function [tables, notes, check, marks, qual, runline] = local_gamma_difftrt_marks(rel, tables, ciperc, nocc, ...
    surface_target, reltype, label, gi)
%Unit 10c: mark, in the report's variance-component and participant tables,
%the means the Gamma 15/16 gate did not certify at this report's selection
%(psyrat_gamma_difftrt_mark_table; owner ruling 1 of 2026-11-20). The marks
%come from the gate evaluated at report time for this selection when the
%label was re-resolved with the gate ('evaluate_gate'; label.gate_record),
%else from the stored record, which covers the default selection only
%(psyrat_gamma_difftrt_gate_lines). NOTES holds, per marked table, the line
%for its header; empty fields are not set, so an unmarked table's file is
%unchanged. CHECK is the stored-record check, made ONCE here from the
%gate-input record GI of this report call (unit 9b round 2: the values
%digest is the expensive part, computed once by the caller) and passed on to
%the sensitivity header. A failure costs the marks, never the report, and is
%said on the console.
%MARKS (second review of 999267d, finding 9): the marks themselves
%(F.mean_not_certified), for the sensitivity table's fitted-prior cells; []
%when they could not be made, which marks nothing there either.
%QUAL (review of f807153, Major): the 'evaluated' output itself when the
%marks come from a gate evaluated at report time, [] otherwise, so that the
%sensitivity file's header speaks from the verdict whose marks its cells
%carry.
notes = struct();
check = [];
marks = [];
qual = [];
%RUNLINE (G184): whether the fit passed the stricter check of these two
%analyses, at this selection, for the header of every other file.
runline = 'Fit qualification: assessment unavailable.';
try
    if nargin >= 8 && isstruct(gi)
        check = psyrat_gamma_difftrt_qualification('stored_record_check', rel, ...
            struct('gate_inputs', gi));
    end
    sel = struct('CI', ciperc, 'reltype', reltype);
    if ~isempty(nocc)
        sel.nocc = nocc;
    end
    if ~isempty(surface_target)
        sel.surface_target = surface_target;
    end
    if isstruct(label) && isscalar(label) && isfield(label,'gate_record') && ...
            isstruct(label.gate_record) && ~isempty(label.gate_record)
        %one source for the mark state (final review, Major 2): the
        %'evaluated' entry with the resolver's whole output, as the
        %provenance line of the evaluation (local_gamma_difftrt_with_gate)
        F = psyrat_gamma_difftrt_gate_lines('evaluated', rel, label, sel, 'report');
        qual = F;
    else
        F = psyrat_gamma_difftrt_gate_lines(rel, sel, check);
        check = F.record_check;
    end
    marks = F.mean_not_certified;
    if ~isempty(F.run_line)
        runline = F.run_line;
    end
    if isfield(tables,'varcomp')
        [T, lines] = psyrat_gamma_difftrt_mark_table(tables.varcomp, F.mean_not_certified, 'varcomp');
        if ~isempty(lines)
            tables.varcomp = T;
            notes.varcomp = lines;
        end
    end
    if isfield(tables,'ssrel')
        [T, lines] = psyrat_gamma_difftrt_mark_table(tables.ssrel, F.mean_not_certified, ...
            'ssrel', reltype);
        if ~isempty(lines)
            tables.ssrel = T;
            notes.ssrel = lines;
        end
    end
catch err
    fprintf('psyrat_report: the marks of uncertified means could not be made (%s).\n', ...
        err.identifier);
end
end

function tf = local_gamma_difftrt_label_current(L, REL)
%Code review of the solfix2 diff, M1. Whether the label struct L may be
%printed for REL as REL and the installed code are now: the resolver's
%service psyrat_gamma_difftrt_qualification('label_current',L,REL). A label
%in which no analysis shows a validated label is not asked about (true:
%nothing to withdraw). Anything but an explicit true, an error included, is
%false (fails closed). The same rule as local_gamma_difftrt_label_current in
%psyrat_startview_dynrel.m.
tf = true;
try
    validated = false;
    for an = {'analysis15','analysis16'}
        if isstruct(L) && isscalar(L) && isfield(L,an{1}) && isstruct(L.(an{1})) && ...
                isfield(L.(an{1}),'status') && strcmp(L.(an{1}).status,'validated_label')
            validated = true;
        end
    end
    if ~validated
        return
    end
    tf = isequal(psyrat_gamma_difftrt_qualification('label_current', L, REL), true);
catch
    tf = false;
end
end

function [tbl, note] = local_gamma_difftrt_sensitivity(rel, ciperc, nocc, surface_target, check, gi, marks, qual)
%Unit 10b: the prior-sensitivity table of a Gamma 15/16 result, every stratum
%stacked (a Stratum column tells them apart), and its header lines: the
%stratum-independent lines once, then each stratum's own lines (status,
%selection, fitted occasion count, fit qualification, reason legend). The
%rows of each stratum come from psyrat_gamma_difftrt_sensitivity_table, which
%reads the stored record and never computes one, at this report's
%selection: its interval width, its occasion n' request and its surface
%target. The trial n' is the stored per-event reference rule, as for the
%report's other tables. The words come from
%psyrat_gamma_difftrt_sensitivity_rows, the same function the viewer uses.
%Both never throw, so a damaged record costs this file its numbers, not the
%report its other files.
%MARKS (second review of 999267d, finding 9): the marks the caller applied to
%the variance table (local_gamma_difftrt_marks), passed on to the formatter
%for the fitted-prior cells; [] marks nothing.
if nargin < 7
    marks = [];
end
%QUAL (review of f807153, Major): the evaluated qualification output that
%goes with MARKS, passed on as the formatter's 7th argument; [] keeps the
%stored-record header.
if nargin < 8
    qual = [];
end
sel = struct('CI', ciperc);
if ~isempty(nocc)
    sel.nocc = nocc;
end
if ~isempty(surface_target)
    sel.surface_target = surface_target;
end
nstrata = 1;
if isfield(rel,'out') && isstruct(rel.out) && isfield(rel.out,'labels') && ...
        iscell(rel.out.labels) && ~isempty(rel.out.labels)
    nstrata = numel(rel.out.labels);
end
tbl = table();
note = cell(0,1);
try
    %The stored-record check of the fit qualification, made once for all
    %strata (it hashes the summary code; psyrat_gamma_difftrt_gate_lines).
    %Unit 10c with unit 9b round 2: the check the caller made once from this
    %call's gate-input record (CHECK); made here from GI only when the caller
    %has none.
    if nargin < 5
        check = [];
    end
    if isempty(check) && nargin >= 6 && isstruct(gi)
        check = psyrat_gamma_difftrt_qualification('stored_record_check', rel, ...
            struct('gate_inputs', gi));
    end
    G0 = psyrat_gamma_difftrt_gate_lines(rel, sel, check);
    check = G0.record_check;
    for s = 1:nstrata
        T = psyrat_gamma_difftrt_sensitivity_table(rel, s, sel);
        D = psyrat_gamma_difftrt_sensitivity_rows(T, rel, s, sel, check, marks, qual);
        if s == 1
            note = D.head_common;
            tbl = D.table;
        else
            tbl = [tbl; D.table]; %#ok<AGROW>
        end
        note = [note; D.head_stratum]; %#ok<AGROW>
    end
catch err
    %Round 2: a display defect must not fail the report or change its other
    %files. The sensitivity file is still written and says what happened.
    id = err.identifier;
    if isempty(id)
        id = 'unidentified';
    end
    msg = sprintf(['Prior sensitivity: the table could not be formatted (%s); no ' ...
        'sensitivity row is shown.'], id);
    %round 3: never silent; one console line with the identifier
    fprintf('psyrat_report: the prior-sensitivity table could not be formatted (%s).\n', id);
    tbl = table({msg}, 'VariableNames', {'Status'});
    note = {msg};
end
end


function [T, note] = local_sserr_table(psyrat_data)
%Flatten the subject-level (sserr) per-participant coefficients into ONE long
%table -- a render-free port of the psyrat_savesscoeffs CSV loop. Each stratum's
%relsummary.group(gloc).event(eloc).ssrel_table already holds the per-subject
%columns; this selects the exported subset (matching psyrat_savesscoeffs's column
%order), prepends the Group/Event stratum labels, and stacks them (addvars +
%vertcat, the local_dod_tables idiom). The dep_* columns hold the SELECTED
%coefficient (dependability or generalizability); the returned note (also written
%into the export header) records which, mirroring the viewer's export relabeling.
rs  = psyrat_data.relsummary;
rel = psyrat_data.rel;
[gnames, ngroups] = local_stratum_names(rel.groups);
[enames, nevents] = local_stratum_names(rel.events);

% The per-subject columns psyrat_savesscoeffs writes, in its order.
cols = {'id','ind2include','trls','dep_pt','dep_ll','dep_ul',...
    'icc_pt','icc_ll','icc_ul','sem_pt','sem_ll','sem_ul','ss_errvar'};

parts = cell(ngroups*nevents,1);
k = 0;
for gloc = 1:ngroups
    for eloc = 1:nevents
        t = rs.group(gloc).event(eloc).ssrel_table;
        t = t(:, cols);
        % prepend Event then Group so the final order is Group, Event, id, ...
        t = addvars(t, repmat(enames(eloc),height(t),1), ...
            'Before', 1, 'NewVariableNames', 'Event');
        t = addvars(t, repmat(gnames(gloc),height(t),1), ...
            'Before', 1, 'NewVariableNames', 'Group');
        k = k + 1;
        parts{k} = t;
    end
end
T = vertcat(parts{:});
if ~isempty(psyrat_gamma_trt_mean_notice(rel))
    %also for a summary that an earlier version stored with these averages
    T{:,{'sem_pt','ss_errvar'}} = NaN;
end

if isfield(rs,'gcoeff_name') && strcmpi(rs.gcoeff_name,'gen')
    note = 'Subject-level coefficient (dep_* columns): Generalizability';
else
    note = 'Subject-level coefficient (dep_* columns): Dependability';
end
end

function [T, note] = local_curve_table(psyrat_data, ciperc, ntrials)
%Tabulate the reliability-as-a-function-of-trial-count curve -- the headless
%analog of the GUI trials plot, which the viewers only render. One-facet designs
%use psyrat_rel_sing; test-retest designs use psyrat_rel_trt: the SAME calc calls,
%components, and coefficient sourcing the plot functions use (psyrat_depvtrialsplot
%/ psyrat_trt_relvtrialsplot as driven by psyrat_relfigures), so the table matches
%the plot. That parity is an invariant to MAINTAIN, not an observation: until
%RC-10 the 'trt' branch and the plot matched each other only because both omitted
%nocc, so both disagreed with the summary tables in the same export. If you change
%a calc call here, change the matching plot function, and check both against the
%coefficient psyrat_relsummary computed.
%Flat long layout: one row per stratum (Group x Event) x n trials, with
%the selected coefficient's lower/point/upper limit over n = 1..ntrials.
rs  = psyrat_data.relsummary;
rel = psyrat_data.rel;
a   = rel.analysis;
[gnames, ngroups] = local_stratum_names(rel.groups);
[enames, nevents] = local_stratum_names(rel.events);

% Coefficient index (1 = dependability/absolute, 2 = generalizability/relative),
% sourced exactly as psyrat_relfigures feeds the plots. RC-31: that is gcoeff for
% EVERY design tabulated here, trt_diff included. This table is per-condition in
% all of them -- see local_curve_series, where each branch reads per-condition
% components -- and per-condition output follows gcoeff, the contract stated at
% psyrat_trt_coeflabel.m:94-99. trt_diff was special-cased to rs.diffgcoeff, which
% applied the difference-score selector to a per-condition quantity and put this
% export out of step with the per-condition summary rows in the same export. The
% genuine difference-score curve is a separate table (local_diffcurve_table); that
% one follows diffgcoeff.
[~,~,eventLabel,eventProblem] = psyrat_gaussian9_pair_label(psyrat_data);
if ~isempty(eventProblem)
    T = cell2table(cell(0,6),'VariableNames',{'Group','Event','n_trials', ...
        'Reliability_LowerLimit','Reliability_PointEstimate','Reliability_UpperLimit'});
    note = ['Per-event reliability curve ' lower(eventProblem) '.'];
    return
elseif ~isempty(eventLabel)
    clab = eventLabel;
    gc = 1 + strcmp(clab,'Generalizability');
else
    gc = rs.gcoeff;
    if gc == 2
        clab = 'Generalizability';
    else
        clab = 'Dependability';
    end
end

cols = {'Group','Event','n_trials', ...
    [clab '_LowerLimit'], [clab '_PointEstimate'], [clab '_UpperLimit']};
data = cell(ngroups*nevents*ntrials, numel(cols));
r = 0;
for gloc = 1:ngroups
    for eloc = 1:nevents
        [ll,pt,ul] = local_curve_series(a, rs, gc, gloc, eloc, ntrials, ciperc);
        for i = 1:ntrials
            r = r + 1;
            data(r,:) = {gnames{gloc}, enames{eloc}, i, ...
                round(ll(i),4), round(pt(i),4), round(ul(i),4)};
        end
    end
end
T = cell2table(data,'VariableNames',matlab.lang.makeValidName(cols));

%RC-31. This series is PER-CONDITION for every analysis tabulated here, the two
%difference designs included, so it must not be labeled a difference score. Both
%were: ic_diff reads sd_id, which psyrat_relsummary.m:4553 builds as
%sqrt(squeeze(idvar(:,eloc,eloc))) -- the DIAGONAL of the cross-condition
%covariance, i.e. one condition -- and trt_diff reads the per-condition SD draws
%the same way. A reader who took the old note at its word would have read a
%per-condition coefficient as the reliability of the contrast they care about.
%On a difference design the qualifier still earns its place, because a genuine
%difference-score curve is exported alongside this one and the two must be
%distinguishable in a standalone file.
if strcmp(a,'ic_diff') || strcmp(a,'trt_diff')
    note = ['Reliability-vs-n curve coefficient: ' clab ...
        ' (per condition, not the difference score)'];
else
    note = ['Reliability-vs-n curve coefficient: ' clab];
end
end

function [T, note] = local_diffcurve_table(psyrat_data, ciperc, ntrials)
%Tabulate the DIFFERENCE-SCORE reliability-as-a-function-of-trial-count curve for
%the two-facet difference design -- the headless analog of
%psyrat_trt_diffvtrialsplot, and the difference-score companion to
%local_curve_table's per-condition series. Figure/table parity is the same
%invariant to MAINTAIN here as there: same kernel, same components, same
%coefficient sourcing. If you change one, change the other.
%
%Flat long layout: one row per Group x n. There is no Event column, and that is
%the point -- a difference between two conditions is not stratified by condition.
%
%Coefficient: diffgcoeff, the separately selected difference-score error type,
%per the contract at psyrat_trt_coeflabel.m:94-99. The per-condition table
%follows gcoeff.
rs  = psyrat_data.relsummary;
rel = psyrat_data.rel;
[gnames, ngroups] = local_stratum_names(rel.groups);

if isfield(rs,'diffgcoeff') && ~isempty(rs.diffgcoeff)
    gc = rs.diffgcoeff;
else
    gc = 1;
end
if gc == 2
    clab = 'Generalizability';
else
    clab = 'Dependability';
end

cols = {'Group','n_trials', ...
    [clab '_LowerLimit'], [clab '_PointEstimate'], [clab '_UpperLimit']};
data = cell(ngroups*ntrials, numel(cols));
r = 0;
for gloc = 1:ngroups
    [ll,pt,ul] = local_diffcurve_series(rs, gc, gloc, ntrials, ciperc);
    for i = 1:ntrials
        r = r + 1;
        data(r,:) = {gnames{gloc}, i, ...
            round(ll(i),4), round(pt(i),4), round(ul(i),4)};
    end
end
T = cell2table(data,'VariableNames',matlab.lang.makeValidName(cols));

%The estimand caveat rides in the note because it cannot be recovered from the
%columns: n is the count in BOTH conditions, while the headline difference score
%in the overall table is computed at the observed (possibly unequal) per-
%condition counts, so the two need not coincide.
note = ['Difference-score reliability-vs-n curve coefficient: ' clab ...
    ' (n = trials per condition, equal in both; the overall table''s ' ...
    'difference score uses the observed per-condition counts)'];
end

function [ll,pt,ul] = local_diffcurve_series(rs, gc, gloc, ntrials, ciperc)
%Compute one group's difference-score curve over n = 1..ntrials, replicating the
%exact calc call psyrat_trt_diffvtrialsplot makes. Returns column vectors.
%
%psyrat_diffrel_trt takes a scalar pair obs = [nX nY] and has no range mode
%(unlike psyrat_rel_sing/psyrat_rel_trt, which the per-condition series above
%calls once for the whole range), so this loops and adapts the returned struct to
%(ll,pt,ul). obs = [n n] projects equal counts in both conditions -- the same
%convention psyrat_rel_diffdynrel_trt:178 uses, and the only one on which n
%remains a plain trial count.
if ~isfield(rs,'group') || ~isfield(rs.group,'diffcomp')
    error('psyrat_report:nodiffcomp', ...
        ['relsummary.group.diffcomp is not populated, so the difference-score ' ...
        'components are unavailable. How to fix: run psyrat_relsummary with ' ...
        '''analysis'',''trt_diff'' on these data before calling psyrat_report.']);
end

if isfield(rs,'nocc') && ~isempty(rs.nocc)
    nocc = rs.nocc;
else
    nocc = 1;
end

if gc == 2
    diff_est = 'gen';
else
    diff_est = 'dep';
end

dc = rs.group(gloc).diffcomp;
blockargs = {'bp',dc.bp,'bpi',dc.bpi,'bpo',dc.bpo, ...
    'bt',dc.bt,'bo',dc.bo,'boi',dc.boi, ...
    'er_var',dc.er_var,'er_cov',dc.er_cov};

ll = zeros(ntrials,1); pt = zeros(ntrials,1); ul = zeros(ntrials,1);

%One warning per CALL from the kernel, and this loops it ntrials times, so
%suppress the shared identifier, aggregate, and report once -- the idiom
%psyrat_admissibility_warn's own help prescribes for loop callers and
%psyrat_rel_diffdynrel_trt.m:152-202 already uses. At obs = [n n] every adjusted
%block reduces to raw/n, so admissibility here does not vary with n: this either
%never fires or fires at all ntrials points identically, which is exactly what
%aggregation is for. See the fuller note in psyrat_trt_diffvtrialsplot.
adm_ws = warning('off','psyrat:negerrvar');
restoreWarning = onCleanup(@() warning(adm_ws)); %also after an error (G234)
adm_all = [];
for n = 1:ntrials
    ds = psyrat_diffrel_trt(blockargs{:}, ...
        'obs',[n n],'nocc',[nocc nocc], ...
        'reltype',rs.reltype,'est',diff_est,'CI',ciperc);
    ll(n) = ds.ll; pt(n) = ds.pt; ul(n) = ds.ul;
    if isfield(ds,'admissibility')
        adm_all = [adm_all, ds.admissibility]; %#ok<AGROW>
    end
end
clear restoreWarning
psyrat_admissibility_warn(adm_all);
end

function sigi = local_sigtrl(d, wp_resid)
%Trial main effect (sigma_i) draws for one one-facet stratum, returned as an SD
%vector shaped like the residual SD it will be combined with.
%
%The component is stored under a different field name per analysis, because each
%branch of psyrat_relsummary builds its own data struct: the one-facet model
%stores an SD directly (sig_trl); the single-session difference stores a per-
%event SD (sd_trl); the subject-level difference stores the trial covariance and
%the per-event value is its diagonal, a VARIANCE, hence the sqrt. Checked in that
%order because the difference structs carry trl_varcov as well, and sd_trl is the
%unambiguous per-event SD.
%
%Legacy result structs produced before the trial main effect was modeled carry
%none of these; those return zeros, which reduces the coefficient to the prior
%behavior (sigma_i = 0, dependability == generalizability) rather than erroring.
sigi = zeros(size(wp_resid));
if isfield(d,'sig_trl') && isfield(d.sig_trl,'raw') && ~isempty(d.sig_trl.raw)
    sigi = d.sig_trl.raw;
elseif isfield(d,'sd_trl') && isfield(d.sd_trl,'raw') && ~isempty(d.sd_trl.raw)
    sigi = cell2mat(d.sd_trl.raw);
elseif isfield(d,'trl_varcov') && isfield(d.trl_varcov,'raw') && ...
        ~isempty(d.trl_varcov.raw)
    sigi = sqrt(max(cell2mat(d.trl_varcov.raw),0));
end
sigi = sigi(:);
end

function [ll,pt,ul] = local_curve_series(a, rs, gc, gloc, eloc, ntrials, ciperc)
%Compute one stratum's reliability curve over n = 1..ntrials, replicating the
%exact calc call the matching plot function makes. Returns column vectors.
d = rs.data.g(gloc).e(eloc);
switch a
    case 'ic'
        % wp is the TOTAL within-person SD and sigma_i is passed separately so
        % psyrat_rel_sing can subtract it back out for the relative coefficient.
        % Both are required: passing 'i' against a residual-only wp leaves
        % dependability unchanged and corrupts generalizability (RC-02).
        sigi = local_sigtrl(d, d.sig_e.raw);
        [ll,pt,ul] = psyrat_rel_with_point(@psyrat_rel_sing,d,'gcoeff',gc,'metric','global',...
            'bp',d.sig_u.raw,'wp',sqrt(d.sig_e.raw.^2 + sigi.^2),'i',sigi,...
            'obs',[1 ntrials],'CI',ciperc);
    case 'ic_diff'
        % RC-31. PER-CONDITION between-/within-person SDs, not difference-score
        % ones as this comment used to claim: psyrat_relsummary.m:4553 builds
        % sd_id as sqrt(squeeze(idvar(:,eloc,eloc))), the diagonal of the
        % cross-condition covariance. Same components psyrat_depvtrialsplot uses,
        % and correctly driven by gcoeff; only the description was wrong.
        bp = cell2mat(d.sd_id.raw);
        wp = exp(cell2mat(d.b_sigma.raw));
        sigi = local_sigtrl(d, wp);
        [ll,pt,ul] = psyrat_rel_sing('gcoeff',gc,'metric','global',...
            'bp',bp,'wp',sqrt(wp.^2 + sigi.^2),'i',sigi,...
            'obs',[1 ntrials],'CI',ciperc);
    case 'trt'
        % RC-10. Plain test-retest at the SELECTED occasion estimand, matching
        % the trt_diff branch below and psyrat_trt_relvtrialsplot. This branch
        % previously passed no nocc, so it defaulted to n'_o = 1 while the
        % summary tables in the same export used the k the user chose. The
        % comment that stood here justified that by pointing at the plot
        % function -- which had the same omission -- and called n'_o = 1 "the
        % toolbox's deliberate default". The deliberate default is
        % noccmode = 1; when the user selects the multi-occasion composite,
        % every other consumer honors k and this curve now does too.
        if isfield(rs,'nocc') && ~isempty(rs.nocc)
            nocc = rs.nocc;
        else
            nocc = 1;
        end
        [ll,pt,ul] = psyrat_rel_with_point(@psyrat_rel_trt,d,'gcoeff',gc,'reltype',rs.reltype,...
            'bp',d.sig_id.raw,'bo',d.sig_occ.raw,'bt',d.sig_trl.raw,...
            'txp',d.sig_trlxid.raw,'oxp',d.sig_occxid.raw,'txo',d.sig_trlxocc.raw,...
            'err',d.sig_err.raw,'obs',[1 ntrials],'nocc',nocc,'CI',ciperc);
    case 'trt_diff'
        % RC-31. PER-CONDITION two-facet reliability at the selected occasion
        % estimand, per psyrat_depvtrialsplot's trt_diff branch. This calls
        % psyrat_rel_trt, the plain two-facet kernel, on the per-condition
        % components (sig_id and friends are the covariance diagonals stored as
        % SD draws) -- it is NOT a difference kernel, and the comment that stood
        % here called it "two-facet difference", which is what made feeding it
        % diffgcoeff look reasonable. The genuine difference-score curve is
        % local_diffcurve_series.
        if isfield(rs,'nocc') && ~isempty(rs.nocc)
            nocc = rs.nocc;
        else
            nocc = 1;
        end
        [ll,pt,ul] = psyrat_rel_trt('gcoeff',gc,'reltype',rs.reltype,...
            'bp',d.sig_id.raw,'bo',d.sig_occ.raw,'bt',d.sig_trl.raw,...
            'txp',d.sig_trlxid.raw,'oxp',d.sig_occxid.raw,'txo',d.sig_trlxocc.raw,...
            'err',d.sig_err.raw,'obs',[1 ntrials],'nocc',nocc,'CI',ciperc);
    otherwise
        error('psyrat_report:curve', ...
            'No reliability-vs-n curve is defined for analysis ''%s''.', a);
end
ll = ll(:); pt = pt(:); ul = ul(:);
end

function [names, n] = local_stratum_names(field)
%Stratum labels for a group/event field, mirroring the plot functions' handling:
%the literal 'none' sentinel means a single unlabeled stratum (''); otherwise the
%field is the list of stratum names. Returns a cellstr and its count.
if strcmpi(field,'none')
    names = {''};
    n = 1;
else
    names = cellstr(string(field(:)));
    n = numel(names);
end
end

function name = local_dataset_name(psyrat_data)
%Dataset identity for the export header. Prefer the saved data's recorded source
%filename (rel.filename, matching the GUI viewers); fall back to the loaded
%long-format table's source (raw.filename) so in-memory / scripted runs that
%never set rel.filename still record a dataset; then the saved .psyrat name. ''
%when none is available, so the caller omits the Dataset line.
name = '';
if isfield(psyrat_data,'rel') && isstruct(psyrat_data.rel) && ...
        isfield(psyrat_data.rel,'filename') && ~isempty(psyrat_data.rel.filename)
    name = char(string(psyrat_data.rel.filename));
    return;
end
if isfield(psyrat_data,'raw') && isstruct(psyrat_data.raw) && ...
        isfield(psyrat_data.raw,'filename') && ~isempty(psyrat_data.raw.filename) && ...
        (ischar(psyrat_data.raw.filename) || isstring(psyrat_data.raw.filename))
    name = char(string(psyrat_data.raw.filename));
    return;
end
if isfield(psyrat_data,'proc') && isstruct(psyrat_data.proc) && ...
        isfield(psyrat_data.proc,'savename') && ~isempty(psyrat_data.proc.savename)
    name = char(string(psyrat_data.proc.savename));
end
end

function head = local_table_header(psyrat_data, tabletag, provlines, extralines)
%Build the header block written above a table: toolbox + dataset identity, the
%table tag, the shared provenance lines, then any analysis-specific extra lines
%(e.g. the data-splits generalizability lower-bound caveat).
if nargin < 4 || isempty(extralines)
    extralines = {};
end
head = cell(0,1);
head{end+1,1} = sprintf('Table Generated on %s', char(datetime('now')));
% Always identify the toolbox versions, on ONE line (G141): the version that fit
% the model (psyrat_data.ver, or "not recorded" when the stamp is absent) and
% the running version that computed this summary and export. Both are labeled.
% The shared helper writes the same line for every table and viewer export.
head{end+1,1} = psyrat_versionline(psyrat_data);
dataset = local_dataset_name(psyrat_data);
if ~isempty(dataset)
    head{end+1,1} = sprintf('Dataset: %s', dataset);
end
head{end+1,1} = sprintf('Table: %s', tabletag);
if ismember(tabletag,{'cutoff','overall','variance','sscoeffs','sscoeffs_diff'}) && ...
        isfield(psyrat_data,'relsummary') && isfield(psyrat_data.relsummary,'meascutoff')
    rs = psyrat_data.relsummary;
    if isfield(rs,'relcutoff')
        threshold = rs.relcutoff;
    elseif isfield(rs,'depcutoff')
        threshold = rs.depcutoff;
    else
        threshold = [];
    end
    if ~isempty(threshold)
        head{end+1,1} = sprintf('Coefficient cutoff: %.15g',threshold);
        head{end+1,1} = sprintf('Cutoff measure: %s',psyrat_cutoff_measure_label(psyrat_data));
    end
end
if isfield(psyrat_data.rel,'nchains') && isfield(psyrat_data.rel,'niter') && ...
        ~isempty(psyrat_data.rel.nchains) && ~isempty(psyrat_data.rel.niter)
    head{end+1,1} = psyrat_iterline(psyrat_data.rel);
end
head = [head; provlines(:); extralines(:)];
head{end+1,1} = '';
end
