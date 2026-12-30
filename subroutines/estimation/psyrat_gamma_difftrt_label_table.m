function T = psyrat_gamma_difftrt_label_table()
%PSYRAT_GAMMA_DIFFTRT_LABEL_TABLE Analysis-wide qualification policy for Gamma 15/16.
%   The current entries are empty. See psyrat_gamma_difftrt_output_evidence
%   for measured G and D recovery and psyrat_gamma_difftrt_gate_lines for the
%   fit's numerical checks. The original table contract is documented below.
%   T = PSYRAT_GAMMA_DIFFTRT_LABEL_TABLE() returns the label table of the
%   release specification R4_SPEC_CONSOLIDATED.md (revision of 2026-11-19),
%   section 3.4, "The label table": "A table outside the hashed code holds,
%   per analysis: the label, the line of text for a named design or limit,
%   the bounds of the tested region, and the two validated certificates. At
%   the freeze both labels are Development-only."
%
%   DATA ONLY. The function takes no input, reads nothing, keeps no state and
%   contains no logic. It is OUTSIDE BOTH CERTIFICATES on purpose
%   (psyrat_gamma_difftrt_certificate does not list it): filling it after
%   the validation is what issues a label, and section 10 of the
%   specification says that "the filling of the label table after the
%   validation" voids nothing. Nothing that fits a model or computes a
%   number reads it; only psyrat_gamma_difftrt_qualification does, and the
%   test TestGammaDifftrtCertificate shows that a filled table changes no
%   emitted program and no calculator output. The freeze record hashes the
%   table separately (Spec 3.9, 13 item 13).
%
%   LEGACY TABLE CONTRACT. A filled entry identifies an analysis-wide label
%   awarded under the original specification. A result qualified for it only if
%   psyrat_gamma_difftrt_qualification finds that the result's fit
%   certificate and the installed summary certificate equal the validated
%   digests below, that the gate passes for the displayed selection, and that
%   no development-only input, user-supplied prior or user-supplied sampler
%   setting was used (Spec 3.4, "When a result shows the table's label").
%   Under that contract the resolver recorded Development-only with a
%   reason when it withheld an explicit label. Current entries are empty.
%
%   FIELDS. T.schema (1), T.record (where the entries came from: '' until
%   the validation report and freeze record exist; an entry above
%   Development-only is shown only when T.record is not empty, reason
%   label_entry_incomplete otherwise),
%   T.require_installed_fit_side (the reading switch below), and one entry per
%   analysis, T.analysis15 and T.analysis16, each with
%     label     '' for both analyses in the current release. Legacy tables
%               can contain 'development_only', 'experimental' or 'supported'.
%     text      the one line of text a carrier prints with the label: for
%               Experimental the design and the counts named (Spec 9, row
%               "A computational limitation"), and for any validated label
%               the statement that validation gated sensitivity cells below
%               an influence-value k of 0.25 while the product displays
%               cells up to 0.5 (Spec 2, "Label text"; Ruling 2). '' now.
%               WHAT THE TEXT OF A VALIDATED ENTRY MUST STATE (Spec 2,
%               "Label text" and the additions of the rulings of 2026-11-20
%               and 2026-11-27; the standing sentences of the scoring tools,
%               labels.py, STANDING_TEXT). The person who fills the table
%               writes them; nothing here parses the text for them.
%                 - The scope: the validation speaks for datasets whose
%                   transmitted scores are finite, positive, and at least the smallest
%                   normal double (Ruling 2026-11-27, items 1 and 2), and
%                   the validated region is complete occasion grids (Ruling
%                   2026-11-20, item 4).
%                 - That validation gated the sensitivity cells whose
%                   influence-value k was below 0.25 on both sides, while
%                   the product displays cells up to 0.5 (Ruling 2).
%                 - That calibration was established with fixed intercept
%                   prior centers, not for the shipped workflow with
%                   data-derived centers (Instr. 7).
%                 - That the label rests on simulated data and that no real
%                   two-occasion dataset was fitted.
%                 - For Experimental, in addition, the design and the counts
%                   of the computational limitation (Spec 9, row "A
%                   computational limitation"; Spec 1.1, choice 7).
%               The clause that a result can carry the label while some
%               means are marked "not certified" need not be written here:
%               every carrier appends it (psyrat_gamma_difftrt_lines,
%               'general_clause').
%     region    the bounds of the tested region (Spec 9, "Tested region":
%               "the range spanned by the design values of the eight cells
%               and D1"). Each bound is [] (not set: not checked) or a
%               two-element [lowest highest], inclusive, read per fitted
%               stratum from the stored design of the result:
%                 participants        NSUB of out.gamma_difftrt_design{s}
%                 occasions           NOCC of the same record (FITTED
%                                     occasion levels, never the D-study
%                                     projection count)
%                 moderators          REL.ndim
%                 trials_per_cell     each event's median number of trials
%                                     per occupied cell, as production
%                                     stores it (REL.out.ntrials_ev(:,s));
%                                     one interval for both events (Spec 9)
%                 missing_cell_share  1 - NOID/(NSUB*NOCC), the share of
%                                     participant-by-occasion cells with no
%                                     score. Spec 9 (revision of
%                                     2026-11-27) WITHDREW the earlier
%                                     dimension "up to 10% missing" and
%                                     states the region as complete
%                                     occasion grids (Ruling 2026-11-20,
%                                     item 4): no design fitted through the
%                                     toolbox in the validation has a
%                                     missing cell. Its bound is therefore
%                                     [0 0], so that a result with any
%                                     missing participant-by-occasion cell
%                                     carries the outside-region notice.
%                                     Whether this share is how the notice
%                                     should recognize every grid that is
%                                     not complete is open (Spec 9; Spec
%                                     16.2, item X3).
%                 scores              NOBS, the number of scores
%                 strata              number of fitted strata. Spec 9 does
%                                     not name it; the unit-9 brief does.
%                                     Left [] (not checked) unless the
%                                     maintainer sets it.
%               REQUIRED BOUNDS. Every dimension above except strata is
%               required for an entry whose label is above Development-only:
%               an entry that names Supported or Experimental with any of
%               participants, occasions, moderators, trials_per_cell,
%               missing_cell_share or scores left [] is shown as
%               Development-only (psyrat_gamma_difftrt_qualification, reason
%               label_entry_incomplete). strata is optional.
%               With the cells of the specification's section 6 the region
%               would be 40 to 151 participants, 2 to 3 occasions, 1 to 2
%               moderators, a median of 49 to 341 trials, complete occasion
%               grids (a missing-cell share of 0), about 16,000 to 118,000
%               scores (Spec 9). They are NOT entered here: the region is the
%               envelope of the designs that were actually run, and it is
%               entered with the label.
%     validated_fit_digest      digest of the fit certificate of the
%                               validated code ('' now)
%     validated_summary_digest  digest of the summary certificate of the
%                               validated code ('' now)
%     validated_fit_files_digest  files_digest of the fit certificate of the
%                               validated code (the hash of its file lines
%                               alone, as the 'fit_files' certificate gives
%                               it; '' now). Read ONLY when
%                               require_installed_fit_side is true: the
%                               installed fit side's files must then be one
%                               of these. The specification names two
%                               validated certificates; this third list
%                               serves the reading switch alone.
%   Each digest field may hold one digest (char) or several (cellstr): the
%   original certificate and every certificate re-issued without refitting
%   after the renewal battery passed (owner Ruling 3), so that a result
%   fitted before a re-issue keeps its provenance and, with the switch on,
%   regains its label once the re-issued fit-files digest is listed. An
%   empty digest never matches anything, so a table that names a label
%   without its digests still shows Development-only.
%
%   A COMPLETE ENTRY. An entry whose label is Supported or Experimental is
%   honored only when its text is not empty, every required region bound
%   is set (REQUIRED BOUNDS above) and T.record is not empty. Otherwise the
%   resolver shows Development-only with the reason
%   'label_entry_incomplete:<part>', one per missing part ('text',
%   'record', 'region.<dimension>'), before it hashes anything.
%
%   AT THE FREEZE (Spec 3.4; Spec 13, item 13): both labels
%   'development_only', every text, bound and digest empty. That is the
%   historical state. The current release assigns neither analysis a maturity
%   label. The table has empty entries; numerical fit checks are independent.
%
%   See also PSYRAT_GAMMA_DIFFTRT_QUALIFICATION, PSYRAT_GAMMA_DIFFTRT_CERTIFICATE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

region = struct( ...
    'participants',[], ...
    'occasions',[], ...
    'moderators',[], ...
    'trials_per_cell',[], ...
    'missing_cell_share',[], ...
    'scores',[], ...
    'strata',[]);

T = struct();
T.schema = 1;
T.record = '';
%READING SWITCH, default false (reading 2; the default is a reading of the
%orchestrating session of 2026-11-20, to be confirmed by the maintainer).
%False: a result fitted before a later fit-side edit keeps its fit
%provenance (the operative rule of specification 3.4). True: the files of
%the INSTALLED fit side must also be one of validated_fit_files_digest
%before any validated label is shown (the reading of Ruling 3 that every
%result returns to Development-only after any closure edit "until the
%certificate is re-issued"). See psyrat_gamma_difftrt_qualification,
%READING SWITCH.
T.require_installed_fit_side = false;

T.analysis15 = struct( ...
    'label','', ...
    'text','', ...
    'region',region, ...
    'validated_fit_digest','', ...
    'validated_summary_digest','', ...
    'validated_fit_files_digest','');

T.analysis16 = struct( ...
    'label','', ...
    'text','', ...
    'region',region, ...
    'validated_fit_digest','', ...
    'validated_summary_digest','', ...
    'validated_fit_files_digest','');
end
