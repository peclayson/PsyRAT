function [G,timing] = psyrat_gamma_difftrt_gate(REL,sel,policy_for_test,seam_for_test)
%PSYRAT_GAMMA_DIFFTRT_GATE Convergence and precision gate of the Gamma analyses 15/16.
%   [G,TIMING] = PSYRAT_GAMMA_DIFFTRT_GATE(REL,SEL) decides, for a fitted result of
%   analysis 15 (ic_diff_dynrel_trt) or 16 (ic_diff_dynrel_sserrvar_trt) with
%   the Gamma likelihood on the SD scale, whether each number the toolbox
%   reports for it is CERTIFIED: within the Monte Carlo precision rules of
%   the release specification. Every such number is a posterior mean with
%   an equal-tailed interval, so the gate asks two questions: did the
%   sampler behave (Part 1), and is each mean and each interval endpoint
%   precise enough as a Monte Carlo estimate (Part 2)?
%
%   A WORD ON WORDS. The specification calls a certified mean "numerically
%   reliable" (Spec 3.2, item 4). That phrase means only this: the
%   simulation error of the number, the error that more draws would remove,
%   is within the stated tolerances. It says nothing about the psychometric
%   reliability of a score, which is what the toolbox estimates and what
%   "reliability", "generalizability" and "dependability" name everywhere
%   else. To keep the two apart, this file says "certified" and "Monte Carlo
%   precision" for the gate's verdict.
%
%   This is NOT the generic convergence check. psyrat_checkconv (R-hat below
%   1.1, effective sample size of at least ten per chain) is unchanged and
%   still serves every design, analyses 15/16 included. The gate here is the
%   separate, stricter rule that the release specification adopts for 15/16
%   alone (R4_SPEC_CONSOLIDATED.md, sections 3.2 and 3.3, revision of
%   2026-11-19; cited below as "Spec 3.2" and "Spec 3.3"). It decides a
%   qualification, not whether a fit is kept.
%
%   The gate reads a result and returns a record. It changes nothing in REL,
%   draws no random number, keeps no state between calls, and never throws
%   for any input: damage becomes a failed gate with a reason.
%
%   EVERY NUMBER the gate compares against comes from
%   psyrat_gamma_difftrt_policy. This file holds no threshold.
%
% -------------------------------------------------------------------------
%   WHAT CHANGED IN THE RECORD WITH SCHEMA 2 (policy version 4)
% -------------------------------------------------------------------------
%   Two owner rulings of 2026-11-20 (RULINGS_20261120.md) amended the gate
%   after the specification revision of 2026-11-19 was written. Where this
%   header cites "Spec 3.2" or "Spec 3.3" for the pass rule, the tail-k
%   rule or the refit lists, the rulings govern. Every other criterion is
%   unchanged. A reader of the record needs exactly this list:
%     G.schema                         2 (was 1)
%     G.reason_codes.mean_not_certified
%                                      NEW. {'khat_high','khat_unavailable'},
%                                      from the policy
%     quantities.outcome               NEW VALUE 'mean_not_certified', beside
%                                      'passed', 'failed', 'excluded' and
%                                      'not_gated'
%     quantities.not_certified         NEW COLUMN, the last one. '',
%                                      'khat_high' or 'khat_unavailable'
%     quantities.reason                no longer holds 'khat_high' or
%                                      'khat_unavailable': failures only
%     quantities.tail_only             true for a row in the new state whose
%                                      k was estimated (was: a row FAILED
%                                      through the tail-k rule alone)
%     quantities.c_khat                unchanged ('passed', 'failed',
%                                      'unavailable', 'not_applicable'); it
%                                      no longer decides the gate
%     analysisNN.mean_not_certified    NEW. count (table rows), quantities,
%                                      khat, reasons, n_khat_high,
%                                      n_khat_unavailable, count_at_kind
%                                      (per coefficient kind),
%                                      n_participant_rows
%     analysisNN.whatif_not_a_criterion
%                                      NEW, descriptive, decides nothing
%     analysisNN.counts.mean_not_certified
%                                      NEW
%     analysisNN.codes, .reasons       never hold a tail-k code
%     analysisNN.tail_only.passes_without_tail_only
%                                      now equal to passed
%     analysisNN.worst.frozen          NEW
%     strata(s).sampler.c_frozen, .lp_longest_repeat_run, .lp_frozen_run_min
%                                      NEW
%     reason code 'frozen_chain'       NEW, never retried
%     reason 'sampler_diag_unavailable:lp_unavailable' and ':lp_unusable'
%                                      NEW details of an existing code
%   Each item is described at its place below.
%
% -------------------------------------------------------------------------
%   INPUTS
% -------------------------------------------------------------------------
%   REL  a result struct. Anything that is not a Gamma 15/16 result (family
%        'gamma', gammascale 2, one of the two analysis names) is refused
%        with the reason 'not_gamma_difftrt'.
%   SEL  the selection the reported numbers are computed at; a scalar struct
%        or []. Every field is optional.
%          CI              interval width. Default: policy (0.95).
%          obs, nocc       the D-study projection. Default: policy ([] and
%                          [], which select production's trial-count rule
%                          and one occasion).
%          reltype         the coefficient kinds (1 CE, 2 CS, 3 CES) whose
%                          PARTICIPANT TABLE is gated for analysis 16: a
%                          scalar or a vector of distinct values. Default:
%                          the policy's participant_table.reltype
%                          ([1 2 3]). The group surface is gated for all
%                          three kinds whatever this field holds.
%          ngrid, surface_target
%                          passed to the summary unchanged; absent means the
%                          summary's own default. ngrid must be an integer
%                          of at least 2. The gated corners are the first
%                          and last node of each moderator axis, the
%                          smallest and largest standardized value in the
%                          stratum, and for any ngrid of 2 or more they are
%                          the same points; a small ngrid makes the call
%                          cheaper (see COST). With ngrid = 1 an axis has
%                          one node and the surface would lose corners, so
%                          the gate refuses it ('bad_selection').
%        'fault', the test hook of psyrat_gamma_difftrt_reported_draws, is
%        refused as 'bad_selection': it cannot be reached through the gate.
%        Any other field is passed to that function, which refuses a name it
%        does not know; the gate then fails with
%        'seam_not_ok:unknown_sel_field'.
%   POLICY_FOR_TEST  TEST SEAM, and nothing else. A struct in the layout of
%        psyrat_gamma_difftrt_policy that replaces the policy for this call,
%        so that a test can show that each criterion follows the policy's
%        number. Any call that passes it carries the reason
%        'policy_override' in every stratum, so it can never return a passed
%        gate. Production code must not pass it.
%   SEAM_FOR_TEST  TEST SEAM, and nothing else. A function handle called in
%        place of psyrat_gamma_difftrt_reported_draws, with the same
%        arguments, so that a test can hand the gate a damaged seam result
%        (a row that is not its parameter, a missing corner, a refusal in
%        the second call) and show that the gate's own checks fire. It may
%        also be a struct with the fields 'seam' and 'summary' (either may be
%        absent), the second a handle called in place of
%        psyrat_dynrel_summary for the gate's own variance-table call, so
%        that a test can show what happens when the summary itself stops
%        printing a row. Any call that passes this argument carries the
%        reason 'seam_override' in every stratum, so it can only make the
%        gate fail. Production code must not pass it.
%
% -------------------------------------------------------------------------
%   THE GATED SET (Spec 3.2, "Gated set")
% -------------------------------------------------------------------------
%   Per fitted stratum, one row of the output table per quantity.
%
%   (1) EVERY SAMPLED HYPERPARAMETER. The emitted program
%       (tests/golden/stan/dynrel_gamma_ls_diff_sserr_trt_onefacet.stan; the
%       parameters block is the same for analysis 15) samples 14 SDs, six
%       Cholesky factors of correlation matrices holding 11 correlations,
%       four intercepts, and four slopes per moderator term: 33 parameters
%       with one moderator and 41 with two. The two intercepts of the log
%       means are drawn in generated quantities given the sampled population
%       means; the other two and the slopes are functions of the sampled
%       coordinates. The SDs are gated as the program
%       reports them (sd_X = fixed data scale times the sampled sd_X_unit;
%       the scale is positive, so R-hat, the effective sample sizes, k, and
%       both relative precision rules are the same for either), and the
%       Cholesky factors as their correlations.
%         - Gated THROUGH A VARIANCE-TABLE ROW that is exactly the
%           parameter: the 14 SDs (rows s_X,k), eight correlations (rows
%           rho_p, rho_ps,1, rho_ps,2, rho_i, rho_o, rho_pt, rho_po, rho_io),
%           for analysis 16 a ninth (row rho_sigma1,sigma2), the four
%           intercepts (rows alpha_k(0), logsigma_k(0)) and every slope
%           (rows b_dim,k_j and b_sigma_dim,k_j). "Exactly" is checked, not
%           assumed: the draws of the row must equal the stored draws of the
%           parameter element for element, or the stratum fails with
%           'hyperparameter_row_mismatch'.
%         - Gated DIRECTLY FROM ITS STORED DRAWS, because no row prints it:
%           the person-block correlations cor_id[1,4] and cor_id[2,3] (event
%           1 mean with event 2 log SD, and the reverse), and for an
%           analysis-15 result cor_id[3,4] (the two log SDs), which only the
%           analysis-16 table prints. Their rows are named hyper.cor_id[i,j].
%       G.strata(s).hyperparameters lists every one with the row that gates
%       it, so that none is missed and none is counted twice.
%   (2) THE GROUP SURFACE at the reference profile (every moderator at zero)
%       and at every corner of the moderator grid, for all three coefficient
%       types: G (generalizability, relative error), D (dependability,
%       absolute error) and the two single-observation ICCs. That is
%       12 x (1 + 2^ndim) rows: 36 with one moderator, 60 with two.
%   (3) EVERY ROW OF THE VARIANCE-COMPONENT TABLE: 64 with one moderator and
%       72 with two, plus rho_sigma1,sigma2 for analysis 16. This includes
%       the rows of (1). Those counts describe the table today; the gate
%       does not rely on them (see COMPLETENESS).
%   (4) ANALYSIS 16 ONLY: the participant table, six rows per participant
%       (G, D, both ICCs, the relative-error and the absolute-error SEM) for
%       each coefficient type in SEL.reltype.
%   (5) THE THREE JOINT LOG-LIKELIHOOD SCALARS (total, event 1, event 2),
%       from their stored draws. Rows loglik.joint, loglik.event1,
%       loglik.event2.
%
%   NOT GATED, and recorded so that the choice is visible:
%     - the residual contrast SD of the surface (seam records
%       surface.<profile>.sige). The summary stores it as sige_pt and no
%       table, report, viewer or export prints it, so it is not a "reported
%       quantity". Its rows are in the table with gated = false and full
%       diagnostics (a reading; see READINGS).
%     - the sampled person, trial and cell coordinates (u_po, w_*).
%       They are not hyperparameters; psyrat_checkconv monitors them.
%
%   COMPLETENESS IS CHECKED, NOT ASSUMED. A stratum fails with
%   'gated_set_incomplete:<what>' unless
%     - every sampled hyperparameter has its row (<what> is its Stan name);
%     - the number of moderators, REL.ndim, agrees with the width of the
%       stored slopes (moderator_count);
%     - the surface holds G, D and both ICCs for each coefficient kind at
%       the reference profile and at EVERY corner, two corners with one
%       moderator and four with two (surface);
%     - the gated table rows are, name for name, the rows of the variance
%       table that psyrat_dynrel_summary returns for this result. The gate
%       calls the summary once for that purpose, apart from the seam
%       (varcomp_rows);
%     - that table has at least the number of rows the DESIGN implies
%       (varcomp_fewer_rows_than_design). The name-for-name comparison
%       takes its expected rows from the summary, so on its own it could
%       not notice a summary that stopped printing a row. The lower bound
%       is computed here from the stored result and from nothing the
%       summary returns: 60 + 4 * T + A, with T the number of moderator
%       terms (half the width of the stored slopes b_dim: 1 with one
%       moderator; 3 with two, the two moderators and their product) and A
%       1 for analysis 16 and 0 for analysis 15. The 60 are the rows
%       local_gamma_difftrt_varcomp_table_ls (psyrat_dynrel_summary.m)
%       writes whatever the design: 24 for the six facets (difference
%       variance, two event variances and their covariance each), 8 for
%       the highest-order and observation terms, 6 for the intercepts and
%       residual SDs, 14 SDs and 8 correlations. Each moderator term adds
%       4 slope rows, and local_subj_scale_varcomp_gamma adds the row
%       rho_sigma1,sigma2 for analysis 16. That gives 64 and 72 for
%       analysis 15, 65 and 73 for analysis 16. It is a LOWER bound: a
%       table with more rows than that passes it, and its extra rows are
%       gated like the others;
%     - no row name occurs twice (duplicate_row_name);
%     - for analysis 16, each requested coefficient kind holds six rows for
%       each of NSUB distinct participants, NSUB being the design count the
%       capture read from the Stan data (REL.out.gamma_difftrt_design), not
%       a count taken from the participant table itself (participants,
%       participant_design_count_unavailable,
%       duplicate_participant_row_name).
%   G.strata(s).gated_set records what was found missing.
%
%   THE SAME QUANTITY UNDER TWO NAMES. Two table rows are one parameter on
%   two scales: sigma_k(0) is exp of logsigma_k(0) (b_sigma[k]). Both are
%   printed, with different classes, so both are gated; the note column says
%   so. loglik.joint is the sum of the two event scalars. Any two gated rows
%   whose draws are identical (for example a single-observation ICC and its
%   coefficient when the projection is one trial and one occasion) are
%   marked in the column same_draws_as.
%
% -------------------------------------------------------------------------
%   TWO GATES FROM ONE RESULT (Spec 3.2, first paragraph)
% -------------------------------------------------------------------------
%   The gate of analysis 15 is the set above without (4). The gate of
%   analysis 16 is the gate of analysis 15 plus (4), so it contains it. The
%   two differ by
%     - the participant rows, and
%     - the stratum-level reasons that only the participant side can cause,
%       kept apart in G.strata(s).reasons16 and given to the gate of
%       analysis 16 alone: a failure of the seam or of chain ordering in the
%       second or a later coefficient-kind call (those calls fetch nothing
%       but a participant table), an incomplete participant set, and a
%       duplicated participant row name.
%   ONE LIMIT. The first seam call delivers the surface, the variance table
%   and the first participant table together, and the seam reports a single
%   seam_ok per stratum. A problem confined to the participant table of that
%   first call (a participant value that does not reproduce its stored
%   number, for example) therefore makes the whole stratum 'seam_not_ok',
%   and the gate of analysis 15 fails with it. That is a false fail of
%   analysis 15, never a false pass; it cannot be separated here until the
%   seam reports participant problems apart from the rest.
%   The scale correlation cor_id[3,4] belongs to both gates: it is a sampled
%   hyperparameter, so the gate of analysis 15 holds it whether or not a
%   table prints it.
%   For an analysis-15 result the gate of analysis 16 is 'not_applicable'
%   (applicable false, status 'not_applicable', no reasons); that is not a
%   failure. Columns in15 and in16 of the table give the membership.
%
% -------------------------------------------------------------------------
%   THE CRITERIA
% -------------------------------------------------------------------------
%   PASS RULE (Spec 3.2, "Pass rule, provisional", as settled by Ruling 1 of
%   2026-11-20). A gate passes for an analysis and a stratum only if the
%   sampler diagnostics pass and every quantity of that analysis's set
%   either passes every criterion that applies to it or is in the state
%   'mean_not_certified'; the overall gate passes only if every stratum's
%   does. One failing quantity fails the gate.
%
%   A TAIL-K CROSSING DISQUALIFIES THE QUANTITY ONLY (Ruling 1 of
%   2026-11-20: "A gated quantity whose estimated right-tail k is 0.5 or
%   more (or whose k cannot be estimated, under the existing
%   unavailable-diagnostic rule) is displayed with its mean marked as not
%   certified. It does not fail the fit's gate, and it does not by itself
%   trigger a refit. Every other criterion is unchanged. The record keeps
%   every crossing"). A quantity that meets every criterion that applies to
%   it EXCEPT the tail-k rule has the outcome 'mean_not_certified'. That
%   outcome is neither 'passed' nor 'failed':
%     - it does not fail the gate, and it is on neither refit list, so it
%       never makes a fit refit-eligible and never blocks a refit that
%       another failure allows;
%     - it is never silent: the row carries the outcome, its k (column khat,
%       NaN when it could not be estimated) and which of the two cases it is
%       (column not_certified: 'khat_high' or 'khat_unavailable'), and each
%       analysis and stratum counts and lists such rows
%       (analysisNN.mean_not_certified), so that a display can say "passed;
%       n quantities with mean not certified";
%     - a quantity that fails another criterion as well is 'failed', for
%       that other criterion alone. Its crossing is still on record in
%       c_khat and not_certified.
%   WHY THE RULE IS BY QUANTITY. The tail-k rule applies only to positive
%   unbounded quantities. The generalizability and dependability
%   coefficients and the ICCs are bounded, are gated by an absolute Monte
%   Carlo standard error, and are never under it. A heavy tail in one
%   variance row therefore does not make the mean of a bounded coefficient
%   imprecise, and failing the whole fit for it would remove certified
%   numbers that the crossing does not touch (decision note
%   GATE_DECISIONS_BEFORE_PILOT_20261119.md, item 1).
%
%   PART 1, sampler diagnostics, per stratum (Spec 3.2, "Part 1", and
%   Ruling 2 of 2026-11-20 for the fourth):
%     c_divergent   no divergent transition after warmup, in any chain
%     c_treedepth   no sampling iteration at the maximum tree depth. The
%                   limit is the one recorded with the fit
%                   (sampler_diag.args.max_treedepth), not the shipped
%                   setting, because a count of saturated iterations means
%                   nothing without the limit that applied. A limit that is
%                   missing, that CmdStan's own argument echo contradicts,
%                   or that an observed tree depth exceeds is unavailable.
%     c_ebfmi       E-BFMI of at least the policy minimum in EVERY chain,
%                   computed within each chain (psyrat_nuts_diag, field
%                   ebfmi; not the pooled value CmdStan prints)
%     c_frozen      NO FROZEN STRETCH: in every chain the longest run of
%                   consecutive, exactly equal log-density values (lp__) is
%                   BELOW the policy's gate.lp_frozen_run_min (nine equal
%                   values in a row pass, ten fail). Ruling 2 of
%                   2026-11-20: "A run of 10 or more consecutive identical
%                   log-density values in any chain fails the sampler
%                   criteria. It is classed with divergences and tree-depth
%                   saturation: no refit by adding iterations."
%                   WHAT IT DETECTS. A chain whose log density does not
%                   change has not moved: at each of those iterations the
%                   sampler ended where it began (for NUTS, the point it
%                   selected from the trajectory was the starting point).
%                   R-hat and the effective sample
%                   sizes can pass such a chain (in a review simulation,
%                   one chain frozen for its last 20% passed all of them in
%                   47% of fits and biased a posterior mean by about 0.04
%                   SD), so it needs a criterion of its own.
%                   HOW A RUN IS COUNTED. By exact equality of the stored
%                   values, within one chain, in sampling order. The stored
%                   array is iterations by chains in chain order
%                   (sampler_diag.lp of psyrat_gamma_difftrt_capture), each
%                   column is scanned on its own, and a run never continues
%                   from the end of one chain into the start of the next.
%                   THE NUMBER IS A COUNT OF IDENTICAL CONSECUTIVE VALUES,
%                   NOT OF REPEATS: ten identical values in a row are a run
%                   of ten, a chain in which no value repeats has a longest
%                   run of one, and a longest run below the policy's number
%                   passes. Equal values that are not next to each other
%                   are not a run, and values that differ in their last
%                   digit are not equal. (The R cross-check of the
%                   validation calls the same number
%                   lp_longest_identical_run; the field here keeps its
%                   name, lp_longest_repeat_run.)
%                   WHY THE CUTOFF IS AS LONG AS IT IS. The stored values
%                   are the numbers CmdStan printed, so two DIFFERENT
%                   states can print the same value and look like a run of
%                   two. In the audited fits the stored lp__ has EIGHT
%                   significant digits (audit-existing-fits/RESULTS.md:
%                   lp__ near -21,000 and -102,000, printed to 0.001 and
%                   0.01); the specification (section 16, item 5) and the
%                   decision note say six, which is an error in those
%                   texts. With eight digits the statistical review of
%                   this criterion (UNIT05B_REVIEW_STATS.md, question 5)
%                   puts the chance of such a coincidence at about 2e-5 for
%                   one adjacent pair at the reference size; with six it
%                   would be about 2e-3. The policy's run needs nine such
%                   coincidences in a row, which rounding cannot produce
%                   (a probability of the order of 1e-40 in a 2,000-draw
%                   chain, and 1e-22 with six digits), so the criterion
%                   cannot fail a healthy chain for rounding; a cutoff of
%                   two or three could, and how often would depend on the
%                   size of the dataset. Rounding can join neighbors and
%                   can never break a true run, so it cannot hide a frozen
%                   stretch either.
%                   UNAVAILABLE, AND THEREFORE FAILED, when the capture
%                   stored no log density ('lp_unavailable'; every result
%                   captured before the field existed), when the stored
%                   array has the wrong size or a nonfinite value
%                   ('lp_unusable'), and when chain order is unavailable.
%   and for every quantity of the gated set:
%     c_rhat        rank-normalized split R-hat below the policy maximum
%     c_ess_bulk    bulk effective sample size of at least the minimum
%     c_ess_tail    tail effective sample size of at least the minimum
%
%   PART 2, precision by class (Spec 3.2, "Part 2"). The class of a quantity
%   comes from psyrat_gamma_difftrt_reported_draws (an explicit list, never
%   the values); the directly gated correlations and the log-likelihood
%   scalars are signed (Ruling 1).
%     bounded   (G, D, ICCs)
%       c_mcse_abs        MCSE of the mean at most the absolute tolerance
%     positive  (variance components, SEMs, the 14 SDs; NONNEGATIVE support)
%       c_mcse_rel_mean   MCSE at most tolerance times the absolute mean
%       c_mcse_rel_sd     MCSE at most tolerance times the posterior SD
%       c_ess_lower/upper effective sample size of the indicator "draw at or
%                         below the endpoint" at least the minimum, at each
%                         printed interval endpoint
%       c_khat            estimated right-tail k below the maximum. NOT MET,
%                         it marks the mean as not certified and does not
%                         fail the gate (above). The interval endpoints of
%                         such a quantity stay under c_ess_lower/upper
%                         like those of any other (READINGS, 12).
%     signed    (covariances, correlations, intercepts, slopes, log
%                likelihoods)
%       c_mcse_rel_sd     as above
%       c_ess_lower/upper as above
%   A criterion that does not belong to a class is 'not_applicable' for it:
%   no relative-to-mean rule for a signed quantity (a correlation near zero
%   would always fail one), no tail rule for a bounded or a signed one.
%
%   HOW EACH COMPARISON IS WRITTEN. Every rule is evaluated in the positive
%   form, the form that is true only for an acceptable value (rhat < max,
%   ess >= min, mcse <= tol, khat < max), and a value counts as available
%   only when it is finite. Every comparison with NaN is false, so an
%   unavailable number can never pass; it is reported as 'unavailable', which
%   fails. The two relative rules are PRODUCT comparisons (the standard error
%   against the tolerance times the absolute mean, or times the SD). Nothing
%   is divided, so a mean of exactly zero raises no warning: the rule then
%   reads mcse <= 0 and fails.
%
%   THE ENDPOINTS. The thresholds of c_ess_lower and c_ess_upper are the
%   interval endpoints at the selected width exactly as the summary computes
%   them from these draws, at full precision (the ll and ul of the per-draw
%   seam, which the seam has checked against the stored numbers). They are
%   never rounded: an endpoint rounded for display defines another indicator.
%   The rule applies "at each printed interval endpoint" (Spec 3.2, item 3;
%   Ruling 1). An endpoint counts as printed when the summary stores a number
%   for it (has_printed of the seam record). The directly gated correlations
%   and the three log-likelihood scalars have no printed interval, so the
%   rule is 'not_applicable' for them; their would-be endpoints (the same
%   quantile expression at the selected width) and the effective sample
%   sizes there are still recorded in thr_lower, thr_upper, ess_lower and
%   ess_upper, so the alternative reading can be evaluated from the record
%   (see READINGS).
%
%   STRUCTURAL CONSTANTS (Spec 3.2, "Structural constants"). A quantity is
%   excluded from the gate only when the model contract of the fit names it.
%   The contract is read from the fit's stored convergence record,
%   psyrat_diagnostic_metadata(REL.out.conv.data{s}): permitted_constants
%   (Stan names) and, in results saved before the program of analyses 15 and
%   16 was changed to the coordinates of analysis 10, the zeros that were
%   proved for it, gamma_difftrt_covariance_zeros.names when their status is
%   'assessed_structural_zeros'. A gated quantity can be named only through
%   its Stan name (column stan_name: the hyperparameters and the log
%   likelihoods), because the contract speaks in Stan names.
%     - named, contract value known (a proved zero), every stored draw equal
%       to that value: excluded, outcome 'excluded', exclusion
%       'structural constant (contract)', every criterion 'not_applicable'.
%     - named, but the stored draws are not all equal to the contract value:
%       'structural_constant_value_mismatch', failed.
%     - named, but the fit's record holds no value for the name (the record
%       keeps names and reasons of permitted constants, not their values):
%       'structural_constant_value_unavailable', failed.
%     - constant in the draws and NOT named: 'constant_not_in_contract',
%       failed. Its diagnostics are unavailable. A chain stuck at one value
%       while others move is 'constant_chain', failed.
%   UNDER THE PRESENT CONTRACT NO GATED QUANTITY CAN BE NAMED: it names only
%   the structural entries of Cholesky factors and correlation diagonals (in
%   those earlier results also entries of coefficient_conditional_covariance),
%   none of which is gated. On a real result every constant gated quantity therefore fails.
%
% -------------------------------------------------------------------------
%   REASON CODES
% -------------------------------------------------------------------------
%   A reason is 'code' or 'code:detail'. The code (the text before the first
%   colon) is stable and is what the lists of the policy hold. Details say
%   which building block refused and why. Every code is on exactly one of
%   three lists of the policy.
%
%   On the policy's ALLOWED list (a refit with more iterations may cure it):
%     rhat_high            ess_bulk_low         ess_tail_low
%     ess_endpoint_low     mcse_abs_high        mcse_rel_mean_high
%     mcse_rel_sd_high
%   On the policy's list gate.mean_not_certified_reasons. NOT FAILURES: they
%   mark a quantity (column not_certified) and never appear in a row's
%   reason, in analysisNN.reasons or in analysisNN.codes, so they can
%   neither allow nor block a refit (Ruling 1 of 2026-11-20):
%     khat_high            an ESTIMATED k at or above the maximum
%     khat_unavailable     a k that is not finite (a degenerate tail fit,
%                          ties, too few tail draws)
%   On the policy's NEVER-RETRIED list:
%     divergent_transitions, treedepth_saturated, ebfmi_low, frozen_chain
%                          the four sampler failures (frozen_chain: a run of
%                          identical log-density values at or above the
%                          policy's length; Ruling 2 of 2026-11-20)
%     sampler_diag_unavailable:<detail>
%                          the sampler columns, the tree-depth limit, or the
%                          stored log density (lp_unavailable, lp_unusable)
%                          are missing or unusable
%     rhat_unavailable, ess_bulk_unavailable, ess_tail_unavailable,
%     ess_endpoint_unavailable, mcse_unavailable
%                          the diagnostic is not finite
%     nonfinite_draws      a draw of the quantity is NaN or Inf
%     precision_unavailable  fewer than two chains or too few iterations
%     draws_unavailable    the quantity has no usable draw vector (a log
%                          likelihood the program did not emit, for example)
%     constant_chain, constant_not_in_contract,
%     structural_constant_value_mismatch,
%     structural_constant_value_unavailable
%                          see STRUCTURAL CONSTANTS
%     chain_order_unavailable:<detail>
%                          the draw index of the stratum is absent, not
%                          available, not verified, bound to another stratum,
%                          or no longer matches the stored b draws; <detail>
%                          is the reason of psyrat_gamma_difftrt_chainorder
%     legacy_no_capture    the result has neither draw index nor sampler
%                          diagnostics (fitted before they were recorded)
%     seam_not_ok:<category>
%                          psyrat_gamma_difftrt_reported_draws did not
%                          reproduce the stored numbers; <category> is the
%                          category of its reason
%     gated_set_incomplete:<what>
%                          the gated set is not the full set; see
%                          COMPLETENESS for each <what>
%     hyperparameter_row_mismatch:<stan name>
%                          a table row is not the parameter it should be
%     class_unknown        a quantity has no class
%     building_block_error:<block>:<identifier>
%                          a function the gate calls raised an error; as a
%                          row's reason, the precision kernel did
%     malformed_result, bad_selection, not_gamma_difftrt
%     policy_override, seam_override
%                          a test seam was used (see INPUTS)
%   Reachability. ess_bulk_unavailable and mcse_unavailable can arise only
%   in one corner: an odd number of iterations per chain in which every draw
%   but the middle one of a chain is equal (the split halves leave the
%   middle draw out). class_unknown and hyperparameter_row_mismatch need a
%   seam that returns something other than what it returns today.
%   G.reason_codes repeats the three lists as the policy holds them
%   (allowed, never_retried, mean_not_certified). A failure code on neither
%   refit list never allows a refit.
%
% -------------------------------------------------------------------------
%   OUTPUT: scalar struct G
% -------------------------------------------------------------------------
%   G.schema, G.policy_version, G.policy_source, G.seam_source,
%   G.analysis, G.nstrata
%   G.selection        the selection used (SEL over the policy defaults)
%   G.cost             WHAT THE CALL COST, AS COUNTS (deterministic):
%                      seam_calls and seam_reltypes (one call of the seam per
%                      coefficient kind for analysis 16, one in all for
%                      analysis 15, none when no stratum has chain order),
%                      summaries (three per seam call),
%                      table_summary_calls (the gate's own summary call for
%                      the variance table, 0 or 1), and per stratum ndraws,
%                      rows, gated_rows, ungated_rows, participant_rows,
%                      precision_calls (calls of psyrat_mcmc_precision: one
%                      per table row, gated or not) and chainorder_blocks.
%                      HOW MUCH OF THE WORK IS REPEATED: repeated_seam_calls
%                      (the calls after the first, which recompute the whole
%                      surface and table to fetch one participant table) and
%                      repeated_summaries (three per such call); and per
%                      stratum seam_records (records all seam calls
%                      returned) against seam_records_used (those the gate
%                      diagnosed), the difference being records computed a
%                      second or third time and dropped.
%   G.reason_codes     .allowed and .never_retried, from the policy
%   G.analysis15, G.analysis16   the overall gate of each analysis:
%     applicable       false for analysis 16 on an analysis-15 result, and
%                      for both on a foreign design
%     passed           true only if every stratum passed. A passed gate can
%                      hold quantities whose mean is not certified: read
%                      mean_not_certified.count with it
%     status           'passed', 'failed' or 'not_applicable'
%     evaluable        no stratum has a stratum-level reason of this
%                      gate: chain order, the seam, the sampler arrays and
%                      the tree-depth limit were all available, the gated
%                      set was complete, and no test seam was used. It does
%                      NOT say that every quantity could be assessed: a
%                      single row with an unavailable diagnostic (a
%                      nonfinite draw, an unavailable R-hat) leaves
%                      evaluable true and fails through its own
%                      never-retried code. An unavailable k is not a
%                      failure: it marks the row.
%     refit_allowed    true only when the gate did not pass, is evaluable,
%                      every failure code is on the allowed list and none is
%                      on the never-retried list, in every failing stratum.
%                      Whether a doubling is still left (policy
%                      refit.max_doublings) is the caller's count. The
%                      tail-k codes are not failure codes, so a crossing
%                      alone never makes this true (the gate has then
%                      passed), and a crossing beside a real failure leaves
%                      the decision to the real failure. A frozen chain
%                      makes it false, whatever else failed.
%     reasons, codes   every FAILURE reason, and the distinct codes
%     failing_strata, failing_labels
%     worst            per criterion, the worst result with its quantity,
%                      profile and stratum (fields rhat, ess_bulk, ess_tail,
%                      mcse_abs, mcse_rel_mean, mcse_rel_sd, ess_endpoint,
%                      khat, divergent, treedepth, ebfmi, frozen). For the
%                      two relative rules the value is the ratio of the
%                      standard error to the absolute mean or to the SD,
%                      computed for this report only (Inf when the mean is
%                      zero). frozen holds the longest run of identical
%                      log-density values and the chain it is in.
%     mean_not_certified
%                      THE QUANTITIES IN THE STATE 'mean_not_certified'
%                      (Ruling 1 of 2026-11-20), for this analysis:
%                        count        how many TABLE ROWS at the selection
%                                     the gate was evaluated at. A
%                                     participant quantity of analysis 16
%                                     (a standard error of measurement) is
%                                     one row PER COEFFICIENT KIND, so one
%                                     that is marked at all three kinds
%                                     adds THREE to count. Do not show
%                                     count beside a table of one kind:
%                                     use count_at_kind.
%                        count_at_kind
%                                     1 by 3, for the kinds CE, CS and CES
%                                     in that order: the number of marked
%                                     quantities a display of THAT ONE kind
%                                     holds, namely the marked rows that do
%                                     not depend on the kind (variance
%                                     components and SDs) plus the marked
%                                     participant rows of that kind. Here a
%                                     participant quantity counts once. NaN
%                                     for a kind whose participant table
%                                     was not gated in this call (analysis
%                                     16 with SEL.reltype naming fewer than
%                                     three kinds). For the gate of
%                                     analysis 15, which holds no
%                                     participant row, all three equal
%                                     count.
%                        n_participant_rows
%                                     how many of the count rows are
%                                     participant rows
%                        quantities   their names (in the overall record of
%                                     an analysis each name is preceded by
%                                     'stratum <s>: ')
%                        khat         the k of each; NaN where it could not
%                                     be estimated
%                        reasons      the mark of each: 'khat_high' or
%                                     'khat_unavailable'
%                        n_khat_high, n_khat_unavailable
%                                     the count split by mark
%                      The record of analysis 15 holds rows of the
%                      analysis-15 set only. That of analysis 16 holds
%                      those and the participant rows. Each stratum has its
%                      own record (G.strata(s).analysisNN), and the overall
%                      record sums them.
%     whatif_not_a_criterion
%                      DESCRIPTIVE ONLY. IT DECIDES NOTHING: passed,
%                      refit_allowed, reasons, codes and counts are computed
%                      before it and never read it, and neither does
%                      psyrat_gamma_difftrt_postfit, _finalize or
%                      _qualification. It exists so that the pilot can
%                      measure what reading 13 costs (READINGS): a quantity
%                      whose tail-k rule is unmet is not certified in its
%                      mean, and yet it still fails the fit when the
%                      standard error of that mean misses a relative rule.
%                      The record answers one question: WOULD THIS VERDICT
%                      DIFFER IF THE TWO RELATIVE STANDARD-ERROR RULES
%                      (c_mcse_rel_mean, c_mcse_rel_sd) WERE NOT APPLIED TO
%                      A QUANTITY WHOSE TAIL-K RULE IS UNMET?
%                        question     that question, as text
%                        count, quantities, khat, reasons
%                                     the rows concerned: failed, with no
%                                     failure reason other than
%                                     mcse_rel_mean_high or mcse_rel_sd_high
%                                     (reasons holds them, joined by ';'),
%                                     and with c_khat 'failed' or
%                                     'unavailable'
%                        would_pass   the verdict if those rows were in the
%                                     state 'mean_not_certified' instead
%                        verdict_would_differ
%                                     would_pass differs from passed (it
%                                     can only be: would pass, did not)
%                      Per stratum, and summed over strata in the overall
%                      record (would_pass there needs every stratum).
%     efficiency_notice  .triggered, .ess_kind, .fraction_min, and the
%                      quantities whose effective sample size is below that
%                      fraction of the retained draws. NOT A GATE. The kind
%                      of effective sample size is provisional (policy).
%     tail_only        KEPT WITH THE FIELDS OF POLICY VERSION 3, for readers
%                      of that record. It was made for the owner's question
%                      on one tail-k crossing (Spec section 16, item 1),
%                      which Ruling 1 of 2026-11-20 answered. .count,
%                      .quantities and .khat are the quantities in the
%                      state 'mean_not_certified' whose k was ESTIMATED
%                      (those with an unavailable k are in
%                      mean_not_certified only); .n_khat_crossings, every
%                      quantity with an estimated k at or above the
%                      maximum, whatever else it fails (so the record keeps
%                      every crossing as a count, and the table keeps each
%                      one in c_khat); .n_khat_applicable, the number of
%                      quantities the tail-k rule applies to (the
%                      denominator of a crossing rate); and
%                      .passes_without_tail_only, which is now equal to
%                      passed, because the alternative it described is the
%                      rule.
%     counts           numbers of gated, passed, failed, excluded and
%                      mean_not_certified rows. gated is the sum of the
%                      other four.
%   G.strata(s)        one element per fitted stratum:
%     stratum, label, ndraws, niter, nchains
%     reasons          stratum-level reasons of both gates (something
%                      was unavailable or incomplete)
%     reasons16        stratum-level reasons of the gate of analysis 16
%                      alone (see TWO GATES FROM ONE RESULT)
%     gated_set        what the completeness checks found: ndim,
%                      surface_missing, varcomp_missing, varcomp_extra,
%                      varcomp_rows_min (the lower bound from the design),
%                      varcomp_rows_table (rows of the summary's table),
%                      participants_expected, participants_found
%     analysis15, analysis16   as above, for this stratum
%     sampler          Part 1 sampler outcomes and counts, with the recorded
%                      sampler arguments: c_divergent, c_treedepth, c_ebfmi
%                      and c_frozen (each 'passed', 'failed' or
%                      'unavailable'), their counts, and for the frozen
%                      stretch lp_longest_repeat_run (1 by chains: the
%                      longest run of identical log-density values in each
%                      chain, recorded for every fit, also when it is below
%                      the cutoff; NaN where it could not be counted) and
%                      lp_frozen_run_min (the cutoff the criterion used,
%                      from the policy). available is false when any of the
%                      four outcomes is 'unavailable'.
%     quantities       the PER-QUANTITY TABLE, one row per quantity:
%       name, seam_name, role, class, profile, reltype, stan_name,
%       is_hyperparameter, in15, in16, gated, outcome, reason (FAILURE codes
%       joined by ';'; '' for a row that did not fail), exclusion,
%       mean, pt (the printed mean as the seam reduced it), sd, rhat,
%       ess_bulk, ess_tail, ess_mean, mcse_mean, thr_lower, thr_upper,
%       printed_lower, printed_upper, ess_lower, ess_upper, khat,
%       top1_share, longest_repeat_run, the nine criterion columns c_* (each
%       'passed', 'failed', 'not_applicable' or 'unavailable'),
%       efficiency_notice, tail_only, same_draws_as, note, kernel_status,
%       kernel_reasons, detail, not_certified.
%       OUTCOME is one of
%         'passed'              every criterion that applies is met
%         'mean_not_certified'  every criterion that applies is met except
%                               the tail-k rule (c_khat is 'failed' or
%                               'unavailable'). The row does not fail the
%                               gate. Its mean is NOT certified; its
%                               interval endpoints are, by c_ess_lower and
%                               c_ess_upper (READINGS, 12). Only a positive
%                               quantity can have this outcome, because the
%                               tail-k rule applies to no other class: a
%                               bounded coefficient never has it.
%         'failed'              a criterion other than the tail-k rule is
%                               not met, or the row could not be assessed
%         'excluded'            a structural constant the contract names
%         'not_gated'           recorded without being gated
%       NOT_CERTIFIED is '' when the tail-k rule is met or does not apply,
%       'khat_high' when the estimated k is at or above the maximum (a
%       crossing; khat holds the estimate), and 'khat_unavailable' when k
%       could not be estimated (khat is NaN). It is filled for EVERY gated
%       row that is not excluded, the failed ones included, so the table
%       keeps every crossing; a row is in the state 'mean_not_certified'
%       only when its outcome says so. TAIL_ONLY is true for a row in that
%       state whose mark is 'khat_high'.
%       Participant rows are named participant.<CE|CS|CES>.<id>.<quantity>,
%       because the table can hold more than one coefficient type; seam_name
%       keeps the seam's own name.
%     hyperparameters  one element per sampled hyperparameter: stan_name,
%                      sampled_as, gated_as (the table row that gates it),
%                      via ('varcomp_row' or 'stored_draws'), check and
%                      verified. For 'varcomp_row', check is
%                      'row_equals_stored_field' and verified says that the
%                      row's draws equal the stored draws of the parameter
%                      element for element. For 'stored_draws', check is
%                      'stored_draws_read' and verified says only that the
%                      parameter's stored draws were read and diagnosed;
%                      nothing is compared, because the row is those draws.
%     contract         what was read of the model contract
%     resolved         the settings the summary resolved (ci, target, trial
%                      and occasion counts, moderator axes)
%     lp               THE FROZEN-STRETCH RECORD (Spec section 16, item 5,
%                      settled by Ruling 2 of 2026-11-20). The criterion
%                      c_frozen of the sampler part reads
%                      longest_repeat_run and nothing else of it; run_start,
%                      n_repeats and n_in_runs are descriptive. Per chain:
%                        longest_repeat_run  the largest number of
%                                    consecutive, exactly equal values of
%                                    lp__ (1 when no value repeats). A
%                                    number of VALUES, despite its name:
%                                    ten identical values give 10, not 9;
%                        run_start   the iteration at which the first run
%                                    of that length starts;
%                        n_repeats   the number of iterations whose value
%                                    equals the value of the iteration
%                                    before it. A run of length L
%                                    contributes L - 1;
%                        n_in_runs   the number of iterations that lie in a
%                                    run of length two or more. A run of
%                                    length L >= 2 contributes L. It equals
%                                    n_repeats plus the number of such runs;
%                      and niter, the chain length, so that either count
%                      can be stated as a share of the iterations.
%                      Read from sampler_diag.lp (iterations by chains, in
%                      chain order), the field the capture stores lp__ in.
%                      WHEN IT IS UNAVAILABLE, AND WHAT THE GATE THEN DOES.
%                      (a) The capture counts lp__ among the sampler
%                      columns whose presence decides whether its sampler
%                      record is available, so a fit whose lp__ column is
%                      missing or unreadable has sampler_diag.available
%                      false and fails Part 1 with
%                      'sampler_diag_unavailable:missing_column:lp__'.
%                      CmdStan writes lp__ for every fit, so a result
%                      without it has an incomplete sampler record.
%                      (b) A result captured before lp was stored (the
%                      sampler record has no lp field; 'lp_unavailable'),
%                      and a field of the wrong size or with a nonfinite
%                      value ('lp_unusable'): c_frozen is 'unavailable' and
%                      the stratum fails with
%                      'sampler_diag_unavailable:lp_unavailable' or
%                      ':lp_unusable'. UNDER POLICY VERSION 3 THESE HAD NO
%                      EFFECT ON THE GATE; since Ruling 2 of 2026-11-20
%                      they fail it, like any unavailable sampler
%                      diagnostic.
%                      (c) When chain order is unavailable the record is
%                      not computed ('lp_unavailable'), c_frozen is
%                      'unavailable', and the stratum has already failed
%                      for its chain-order reason; no second reason is
%                      added.
%
%   SECOND OUTPUT: TIMING. TIMING.seconds holds wall-clock seconds per
%   stage: prepare (chain grid, sampler diagnostics, contract, directly
%   gated quantities), seam (one entry per seam call), diagnostics (chain
%   ordering and psyrat_mcmc_precision for the rows of each seam call),
%   table (the gate's own summary call for the variance table), finalize
%   (criteria, tables, the gates) and total. TIMING.cost repeats
%   G.cost. Times are a separate output and never part of G, because G must
%   be identical when the gate is run again on the same stored draws (the
%   renewal battery of Ruling 3 compares gate outputs for equality). The
%   system clock is read through datetime; tic and toc are not used, so a
%   caller's own timer is not disturbed.
%
% -------------------------------------------------------------------------
%   CHAIN ORDER OF A DERIVED QUANTITY
% -------------------------------------------------------------------------
%   Stored draws are pooled over chains and permuted, and every diagnostic
%   here needs them by chain in sampling order. A reported quantity is a
%   function of the stored draws row by row, so its per-draw vector is in
%   the stored order. The gate stacks those vectors of stratum s as columns
%   and passes them to psyrat_gamma_difftrt_chainorder with the stratum's
%   own index record and the binding {stratum s, REL.out.b{s}}; that function
%   refuses an unavailable or unverified index, another stratum's record, and
%   b draws that no longer match the record's fingerprint. Directly gated
%   stored fields go through psyrat_gamma_difftrt_chainorder_field.
%   WHAT THIS DOES NOT PROVE. The low-level function cannot tell where the
%   stacked array came from. That the vectors are those of stratum s in the
%   stored order rests on the seam: it reads stratum s itself and recomputes
%   three draws (first, middle, last) of every quantity. For the rows that
%   are sampled hyperparameters the gate adds an element-by-element
%   comparison with the stored field. A stored field other than b that was
%   reordered on its own after the fit would not be detected by anything
%   (there is no per-field fingerprint).
%
% -------------------------------------------------------------------------
%   READINGS TAKEN WHERE THE SPECIFICATION ADMITS MORE THAN ONE
% -------------------------------------------------------------------------
%   None is an owner ruling; each is flagged in the delivery report.
%   1. "Printed interval endpoint" is read literally: no endpoint rule where
%      no interval is stored. The numbers are recorded all the same.
%   2. The surface residual SD is not a reported quantity (nothing prints
%      it) and is recorded without being gated.
%   3. "All three coefficient kinds" at the default selection is read as:
%      the surface for all three, and the participant table of analysis 16
%      for each of the three, which needs one seam call per kind.
%   4. A constant named by the contract whose value the fit's record does
%      not hold fails as unavailable, because its stored value cannot be
%      "checked against the contract".
%   5. The efficiency notice uses the bulk effective sample size and counts
%      an unavailable one as below the fraction.
%   6. The tree-depth limit is the one recorded with the fit. It is refused
%      when CmdStan's argument echo contradicts it; when no echo was
%      recorded at all, the recorded argument is taken as it stands.
%   7. Whether the endpoint rule applies is a property of the quantity in
%      the result at hand. cor_id[3,4] therefore carries the endpoint rule
%      in both gates of an analysis-16 result (its table prints the
%      interval) and in neither gate of an analysis-15 result.
%   8. A refit of a result with several strata is allowed only if every
%      stratum that did not pass allows one.
%   9. A NaN in a calculator-derived quantity makes the seam not ok (its
%      reduction cannot equal the stored number), so the stratum fails as
%      'seam_not_ok' and not quantity by quantity; 'nonfinite_draws' arises
%      for a directly gated field.
%  10. The gate does not compare the fit with the shipped sampler setting;
%      that belongs to the fit certificate.
%  11. An indicator effective sample size below its minimum at a printed
%      endpoint is "an effective sample size below its threshold" (Spec
%      3.3) and so is refit-eligible.
%   READINGS OF THE RULINGS OF 2026-11-20 (the rulings themselves are the
%   owner's; these are how their words were applied where they leave room):
%  12. THE INTERVAL OF A QUANTITY WHOSE MEAN IS NOT CERTIFIED. Ruling 1 says
%      such a quantity "is displayed with its mean marked as not certified"
%      and that "every other criterion is unchanged"; the adopted
%      instruction (section 2, item 4) says a k of 0.5 or more "prevents
%      certifying the mean as numerically reliable". Both speak of the
%      mean. The endpoints are certified by a rule of their own, the
%      effective sample size of the indicator at each printed endpoint
%      (Spec 3.2, item 3), which is a rank statistic and does not rest on
%      a finite variance. The reading taken: the endpoint criteria apply
%      to such a quantity exactly as to any other; it reaches the state
%      'mean_not_certified' only if they pass, and its interval is then
%      certified while its mean is not. If the endpoint rule fails, the
%      quantity is failed.
%  13. Both relative standard-error rules of the positive class (5% of the
%      mean, 5% of the SD) still apply to such a quantity and still fail
%      the gate, although a standard error that rests on the central limit
%      theorem is itself not reliable when k is at or above 0.5. The
%      ruling says "every other criterion is unchanged", and it is read
%      literally. This reading is with the owner (statistical review of
%      2026-11-20, Major 1). So that the pilot can measure what it costs,
%      each analysis carries the record whatif_not_a_criterion, which says
%      whether the verdict would differ under the other reading and
%      decides nothing.
%  14. "Whose k cannot be estimated" is read as: the tail-k criterion of a
%      positive quantity is 'unavailable' for any reason (the estimator
%      returned no finite k). When the cause is one that also makes another
%      diagnostic unavailable (a constant chain, nonfinite draws, too few
%      draws, an unavailable tail effective sample size), the quantity
%      fails through that other diagnostic, as before.
%  15. A fit captured before the log density was stored has an unavailable
%      frozen-stretch criterion and fails (Ruling 2: an unavailable sampler
%      diagnostic fails). Such a result must be fitted again to qualify.
%  16. The run length is compared within each stratum's own fit; one
%      stratum with a frozen chain fails the overall gate and forbids a
%      refit of the result (reading 8).
%
% -------------------------------------------------------------------------
%   COST
% -------------------------------------------------------------------------
%   The figures below are operation counts. A call reports its own counts
%   in G.cost and its wall-clock seconds per stage in the second output.
%   - The seam dominates: one call of psyrat_gamma_difftrt_reported_draws
%     for all strata for an analysis-15 result, and one per requested
%     coefficient kind for analysis 16 (three at the default selection).
%     Each call costs about three default summaries over every stratum and
%     the full grid (see that function's COST); the second and third calls
%     recompute the surface and the table and keep only the participant
%     table, because the seam returns one kind's table per call. ngrid = 2
%     keeps the same corners at a fraction of that cost. No seam call is
%     made when no stratum has chain order.
%   - One more summary call on a two-node grid, made by the gate itself,
%     supplies the variance table for the completeness check.
%   - The gate's own arithmetic is one call of psyrat_mcmc_precision per
%     row of the table, gated or not: three sorts and six fast Fourier
%     transforms of the split chains, plus a tail fit for a positive
%     quantity. At 8,000 draws that is of the order of milliseconds per
%     row. The lp record does not call the kernel (one pass over each
%     chain). Gated rows per stratum in the gate of analysis 15: 106 with
%     one moderator (36 surface, 64 table, 3 direct correlations, 3 log
%     likelihoods; for an analysis-16 result 65 table rows and 2 direct
%     correlations) and 138 with two (60, 72, 3, 3). The ungated
%     residual-SD rows (3 and 5) are diagnosed as well. Analysis 16 adds 6
%     rows per participant and coefficient kind: 2,700 at 150 participants
%     and three kinds, 900 at one kind.
%   - Memory: the seam holds one draws-by-1 vector per record. The gate
%     brings them into chain order in blocks of at most 64 MB of draws; at
%     the peak a block exists about four times over (the stacked block, two
%     working copies inside psyrat_gamma_difftrt_chainorder, and the
%     chain-ordered result), about 256 MB.
%
%   See also PSYRAT_GAMMA_DIFFTRT_POLICY, PSYRAT_GAMMA_DIFFTRT_REPORTED_DRAWS,
%   PSYRAT_MCMC_PRECISION, PSYRAT_NUTS_DIAG, PSYRAT_GAMMA_DIFFTRT_CHAINORDER,
%   PSYRAT_GAMMA_DIFFTRT_CAPTURE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%Every argument has a default, so that a call with no argument at all is
%refused as 'not_gamma_difftrt' like any other input that is not a result.
if nargin < 1
    REL = [];
end
if nargin < 2
    sel = [];
end
if nargin < 3
    policy_for_test = [];
end
if nargin < 4
    seam_for_test = [];
end

%Start from a record in which nothing has passed. Only a fully checked path
%below sets passed = true.
G = local_empty_gate();
timing = local_empty_timing();
started = local_clock();
try
    [G,timing] = local_run(G,timing,REL,sel,policy_for_test,seam_for_test);
catch err
    %Never throw (Spec 3.2, "Unavailable diagnostics fail"): an unexpected
    %error anywhere is a failed gate, with the identifier. For a Gamma 15/16
    %result the applicability of each analysis is kept, so that the gate of
    %analysis 16 stays 'not_applicable' on an analysis-15 result; for
    %anything else both gates carry the reason.
    which = [true true];
    E = local_empty_gate();
    if local_is_gamma_difftrt(REL)
        which(2) = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
        E.analysis = REL.analysis;
        E.analysis15.applicable = true;
        E.analysis16.applicable = which(2);
    end
    G = local_refuse(E,['building_block_error:gate:' local_id(err)],which);
end
timing.cost = G.cost;
timing.seconds.total = local_clock() - started;
end

% =========================================================================
% The gate
% =========================================================================

function [G,timing] = local_run(G,timing,REL,sel,policy_for_test,seam_for_test)
%--- 1. Policy. Every threshold used below is a field of P. ---------------
P = psyrat_gamma_difftrt_policy();
G.policy_source = 'psyrat_gamma_difftrt_policy';
forced = {};   %reasons a test seam adds to every stratum
if ~isempty(policy_for_test)
    %Test seam: the supplied struct replaces the policy, and the reason
    %'policy_override' keeps the gate from passing.
    P = policy_for_test;
    G.policy_source = 'test_seam_override';
    forced{end+1} = 'policy_override';
end
%The per-draw seam and the summary, or the functions a test put in their
%place (a handle replaces the seam; a struct may replace either).
seam = @psyrat_gamma_difftrt_reported_draws;
summary = @psyrat_dynrel_summary;
if ~isempty(seam_for_test)
    if isstruct(seam_for_test)
        if isfield(seam_for_test,'seam')
            seam = seam_for_test.seam;
        end
        if isfield(seam_for_test,'summary')
            summary = seam_for_test.summary;
        end
    else
        seam = seam_for_test;
    end
    G.seam_source = 'test_seam_override';
    forced{end+1} = 'seam_override';
end
G.policy_version = P.version;
G.reason_codes.allowed = P.refit.allowed_reasons;
G.reason_codes.never_retried = P.refit.never_retried_reasons;
%The codes that mark a quantity's mean as not certified and never fail the
%gate (Ruling 1 of 2026-11-20).
G.reason_codes.mean_not_certified = P.gate.mean_not_certified_reasons;

%--- 2. Design (Spec 3.2, "Scope": analyses 15/16 only). ------------------
if ~local_is_gamma_difftrt(REL)
    G = local_refuse(G,'not_gamma_difftrt',[true true]);
    return
end
is16 = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
G.analysis = REL.analysis;
G.analysis15.applicable = true;
G.analysis16.applicable = is16;
which = [true is16];   %the analyses a refusal below applies to

%--- 3. Selection: SEL over the policy's default selection. ---------------
[selection,seamsel,kinds,why] = local_selection(sel,P);
G.selection = selection;
if ~isempty(why)
    G = local_refuse(G,['bad_selection:' why],which);
    return
end

%--- 4. Strata, counted as the summary and the seam count them. -----------
nstrata = 0;
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && ...
        isfield(REL.out,'labels')
    nstrata = numel(REL.out.labels);
end
if nstrata < 1
    G = local_refuse(G,'malformed_result:no_strata',which);
    return
end
G.nstrata = nstrata;

%--- 5. Per stratum, what does not need the seam: the chain grid, the
%sampler diagnostics, the model contract, and the directly gated draws. ----
mark = local_clock();
ST = repmat(local_empty_state(),1,nstrata);
for s = 1:nstrata
    ST(s) = local_prepare(REL,s,nstrata,is16,selection,P);
end
timing.seconds.prepare = local_clock() - mark;
%Without chain order in any stratum no reported quantity can be assessed,
%so the summaries below would be computed and thrown away.
any_chain = any([ST.chain_ok]);

%--- 6. The per-draw seam: one call for all strata, and for analysis 16 one
%call per requested coefficient kind (the participant table holds one kind
%per call). The records of a call are reduced to rows and then released, so
%at most one call's draws are held at a time. -----------------------------
ncall = 1;
if is16
    ncall = numel(kinds);
end
made = 0;
timing.seconds.seam = nan(1,ncall);
timing.seconds.diagnostics = nan(1,ncall);
if any_chain
    for c = 1:ncall
        sc = seamsel;
        sc.reltype = kinds(c);
        Q = [];
        qerr = '';
        mark = local_clock();
        try
            Q = seam(REL,'all',sc);
        catch err
            qerr = ['building_block_error:seam:' local_id(err)];
        end
        made = made + 1;
        timing.seconds.seam(c) = local_clock() - mark;
        mark = local_clock();
        for s = 1:nstrata
            ST(s) = local_take_seam(ST(s),REL,s,Q,qerr,c,kinds(c),nstrata,is16,P);
        end
        timing.seconds.diagnostics(c) = local_clock() - mark;
        Q = []; %#ok<NASGU> release this call's draws before the next call
    end
end

%--- 7. The variance-component table as the summary itself returns it, by
%a call of the summary that does not pass through the seam. Its symbols are
%what "every reported variance component" (Spec 3.2, "Gated set") means for
%this result: the gated table rows are compared with them name for name in
%local_finalize. Two grid nodes per axis are enough, because the table does
%not depend on the grid. -------------------------------------------------
symbols = cell(1,nstrata);
table_reason = '';
table_calls = 0;
mark = local_clock();
if any_chain
    table_calls = 1;
    try
        target = [];
        if isfield(selection,'surface_target')
            target = selection.surface_target;
        end
        summ = summary(REL,'CI',selection.CI,'ngrid',2, ...
            'obs',selection.obs,'nocc',selection.nocc,'reltype',kinds(1), ...
            'surface_target',target);
        for s = 1:nstrata
            sym = summ.strata(s).varcomp.symbol;
            if ~iscellstr(sym) %#ok<ISCLSTR>
                error('psyrat:gammaDiffTrtGate:table', ...
                    'The summary returned no variance-table symbols.');
            end
            symbols{s} = reshape(sym,1,[]);
        end
    catch err
        table_reason = ['building_block_error:summary:' local_id(err)];
        symbols = cell(1,nstrata);
    end
end
timing.seconds.table = local_clock() - mark;

%--- 8. Criteria, the two gates of each stratum, and the overall gates. ---
mark = local_clock();
strata = repmat(local_empty_stratum(),1,nstrata);
for s = 1:nstrata
    strata(s) = local_finalize(ST(s),s,is16,ncall,kinds(1:ncall),forced,REL,P, ...
        symbols{s},table_reason);
end
G.strata = strata;
G.analysis15 = local_overall(G.analysis15,[strata.analysis15],{strata.label});
if is16
    G.analysis16 = local_overall(G.analysis16,[strata.analysis16],{strata.label});
end
timing.seconds.finalize = local_clock() - mark;

%--- 9. What the call cost, as counts (see COST in the header). -----------
cost = G.cost;
cost.seam_calls = made;
cost.seam_reltypes = kinds(1:made);
cost.summaries = 3 * made;   %each seam call runs the summary for CE, CS and CES
cost.table_summary_calls = table_calls;
%Seam calls after the first recompute the surface and the table of every
%stratum to deliver one more participant table.
cost.repeated_seam_calls = max(made - 1,0);
cost.repeated_summaries = 3 * cost.repeated_seam_calls;
cost.seam_records = [ST.nrecords];
cost.seam_records_used = [ST.nrecords_used];
cost.ndraws = [strata.ndraws];
cost.rows = zeros(1,nstrata);
cost.gated_rows = zeros(1,nstrata);
cost.ungated_rows = zeros(1,nstrata);
cost.participant_rows = zeros(1,nstrata);
cost.precision_calls = zeros(1,nstrata);
cost.chainorder_blocks = [ST.nblocks];
for s = 1:nstrata
    T = strata(s).quantities;
    cost.rows(s) = height(T);
    cost.gated_rows(s) = nnz(T.gated);
    cost.ungated_rows(s) = nnz(~T.gated);
    cost.participant_rows(s) = nnz(strcmp(T.role,'participant'));
    %One call of psyrat_mcmc_precision per table row that reached the
    %kernel, gated or not. The lp record does not use the kernel.
    cost.precision_calls(s) = nnz(~strcmp(T.kernel_status,'not_run'));
end
G.cost = cost;
end

% =========================================================================
% Step 5: one stratum before the seam
% =========================================================================

function st = local_prepare(REL,s,nstrata,is16,selection,P)
st = local_empty_state();
st.label = local_label(REL.out.labels,s);

%Capture records. A result fitted before they existed has neither.
has_di = local_has_entry(REL.out,'draw_index',s);
has_sd = local_has_entry(REL.out,'sampler_diag',s);
legacy = ~has_di && ~has_sd;
if legacy
    st.reasons{end+1} = 'legacy_no_capture';
end

%Chain grid. The stored b draws are brought into chain order through the
%documented entry point; if that is refused, no chain-aware diagnostic can
%be computed for this stratum (Spec 3.2: "a missing chain or draw index ...
%makes the result unqualified").
[xb,okb,whyb] = psyrat_gamma_difftrt_chainorder_field(REL.out,'b',s);
if okb
    st.chain_ok = true;
    st.niter = size(xb,1);
    st.nchains = size(xb,2);
    st.ndraws = st.niter * st.nchains;
    st.index = REL.out.draw_index{s};
    binding = struct('stratum',s);
    binding.order_source = REL.out.b{s};   %assigned separately: may be a cell
    st.binding = binding;
elseif ~legacy
    st.reasons{end+1} = ['chain_order_unavailable:' whyb];
end

%The log density: the longest run of identical values in every chain. Made
%before the sampler part, because the frozen-stretch criterion of Part 1
%reads it (Ruling 2 of 2026-11-20).
st.lp = local_lp(REL.out,s,has_sd,st);

%Part 1, sampler diagnostics.
[st.sampler,st.sampler_codes] = local_sampler(REL.out,s,has_sd,st,P);

%The model contract of this stratum's fit (structural constants).
st.contract = local_contract(REL,s,nstrata);

%Directly gated quantities: the person-block correlations no row prints,
%and the three joint log-likelihood scalars.
if st.chain_ok
    st.rows = local_direct_rows(REL,s,is16,selection,P);
end
end

function [S,codes] = local_sampler(out,s,has_sd,st,P)
%Part 1 of the gate for one stratum (Spec 3.2, "Part 1", first three
%items, and the frozen-stretch criterion of Ruling 2 of 2026-11-20). S holds
%the counts and the four outcomes; codes holds the failure reasons. Each
%outcome is 'passed' only when its input is available AND the positive-form
%comparison holds.
S = struct('available',false,'max_depth',NaN, ...
    'n_divergent',zeros(1,0),'n_divergent_total',NaN, ...
    'n_max_depth',zeros(1,0),'n_max_depth_total',NaN, ...
    'treedepth_observed_max',zeros(1,0), ...
    'ebfmi',zeros(1,0),'ebfmi_min',NaN,'ebfmi_pooled',NaN, ...
    'c_divergent','unavailable','c_treedepth','unavailable', ...
    'c_ebfmi','unavailable','args',struct(),'kernel_reasons',{{}}, ...
    'lp_longest_repeat_run',zeros(1,0),'lp_frozen_run_min',NaN, ...
    'c_frozen','unavailable');
%The longest run of identical log-density values in each chain, copied from
%the lp record so that the sampler part shows the number its criterion
%reads. It is recorded for every fit, also when the run is short and also
%when the rest of the sampler record turns out to be unavailable below.
S.lp_longest_repeat_run = st.lp.longest_repeat_run;
codes = {};
if ~has_sd
    codes = {'sampler_diag_unavailable:field_absent'};
    return
end
sd = out.sampler_diag{s};
need = {'available','reasons','divergent','treedepth','energy','args','args_echo'};
if ~isstruct(sd) || ~isscalar(sd) || ~all(isfield(sd,need))
    codes = {'sampler_diag_unavailable:record_malformed'};
    return
end
S.args = sd.args;
if ~local_is_true(sd.available)
    %The capture's own first reason says why (a missing column, truncated
    %chains, a stratum that was never captured).
    why = 'not_available';
    if iscellstr(sd.reasons) && ~isempty(sd.reasons) %#ok<ISCLSTR>
        why = sd.reasons{1};
    end
    codes = {['sampler_diag_unavailable:' why]};
    return
end

%The tree-depth limit the fit was run with. psyrat_nuts_diag takes it on
%trust, and a limit that is too large hides saturated iterations, so it is
%used only when it was recorded, CmdStan's echo does not contradict it, and
%no observed depth exceeds it.
limit_ok = false;
md = [];
if isstruct(sd.args) && isscalar(sd.args) && isfield(sd.args,'max_treedepth')
    md = sd.args.max_treedepth;
end
if isnumeric(md) && isscalar(md) && isreal(md) && isfinite(md) && md > 0
    limit_ok = true;
    S.max_depth = double(md);
else
    codes{end+1} = 'sampler_diag_unavailable:max_treedepth_unknown';
end
echo = sd.args_echo;
if limit_ok && isstruct(echo) && isscalar(echo) && isfield(echo,'mismatches') && ...
        iscellstr(echo.mismatches) && ...
        any(strncmp(echo.mismatches,'max_treedepth:',numel('max_treedepth:'))) %#ok<ISCLSTR>
    limit_ok = false;
    codes{end+1} = 'sampler_diag_unavailable:max_treedepth_echo_mismatch';
end

N = psyrat_nuts_diag(sd.energy,sd.treedepth,sd.divergent,S.max_depth);
S.n_divergent = N.n_divergent;
S.n_divergent_total = N.n_divergent_total;
S.n_max_depth = N.n_max_depth;
S.n_max_depth_total = N.n_max_depth_total;
S.treedepth_observed_max = N.treedepth_observed_max;
S.ebfmi = N.ebfmi;
S.ebfmi_min = N.ebfmi_min;
S.ebfmi_pooled = N.ebfmi_pooled;
S.kernel_reasons = N.reasons;

%The sampler columns must describe the draws the index describes.
grid_ok = ~any(strcmp(N.reasons,'size_mismatch'));
if st.chain_ok
    want = [st.niter st.nchains];
    grid_ok = grid_ok && isequal(size(sd.energy),want) && ...
        isequal(size(sd.treedepth),want) && isequal(size(sd.divergent),want);
end
if ~grid_ok
    codes{end+1} = 'sampler_diag_unavailable:size_differs_from_draw_index';
end
if limit_ok && ~isempty(N.treedepth_observed_max) && ...
        any(N.treedepth_observed_max > S.max_depth)
    %A depth above the recorded limit shows that the recorded limit is not
    %the one the sampler used.
    limit_ok = false;
    codes{end+1} = 'sampler_diag_unavailable:treedepth_above_recorded_limit';
end

%"No divergent transition after warmup, in any chain." (Spec 3.2)
available = grid_ok && isfinite(N.n_divergent_total);
S.c_divergent = local_outcome(available, ...
    N.n_divergent_total <= P.gate.divergent_max);
if strcmp(S.c_divergent,'failed')
    codes{end+1} = 'divergent_transitions';
elseif strcmp(S.c_divergent,'unavailable') && grid_ok
    codes{end+1} = 'sampler_diag_unavailable:divergent';
end

%"No sampling iteration at the maximum tree depth." (Spec 3.2)
available = grid_ok && limit_ok && isfinite(N.n_max_depth_total);
S.c_treedepth = local_outcome(available, ...
    N.n_max_depth_total <= P.gate.treedepth_saturated_max);
if strcmp(S.c_treedepth,'failed')
    codes{end+1} = 'treedepth_saturated';
elseif strcmp(S.c_treedepth,'unavailable') && grid_ok && limit_ok
    codes{end+1} = 'sampler_diag_unavailable:treedepth';
end

%"E-BFMI of at least [the minimum] in every chain." (Spec 3.2). Every
%chain's value must be finite; all() of an empty vector is true, so an
%empty vector is ruled out first.
available = grid_ok && ~isempty(N.ebfmi) && all(isfinite(N.ebfmi));
S.c_ebfmi = local_outcome(available, ...
    ~isempty(N.ebfmi) && all(N.ebfmi >= P.gate.ebfmi_min));
if strcmp(S.c_ebfmi,'failed')
    codes{end+1} = 'ebfmi_low';
elseif strcmp(S.c_ebfmi,'unavailable') && grid_ok
    codes{end+1} = 'sampler_diag_unavailable:energy';
end

%A FROZEN STRETCH OF A CHAIN (Ruling 2 of 2026-11-20): "A run of 10 or more
%consecutive identical log-density values in any chain fails the sampler
%criteria." In the positive form: the longest run of every chain must be
%BELOW the policy's number, which is the shortest run that fails. The runs
%were counted by local_lp within each chain, so a run can never be made of
%the end of one chain and the start of the next.
%Unavailable, and therefore failed (Spec 3.2, "Unavailable diagnostics
%fail"), when the capture stored no log density, when the stored array is
%unusable, or when chain order is unavailable. In the last case the stratum
%already carries its chain-order reason and no second reason is added.
S.lp_frozen_run_min = P.gate.lp_frozen_run_min;
runs = st.lp.longest_repeat_run;
available = grid_ok && local_is_true(st.lp.available) && ~isempty(runs) && ...
    all(isfinite(runs));
S.c_frozen = local_outcome(available, ...
    available && all(runs < P.gate.lp_frozen_run_min));
if strcmp(S.c_frozen,'failed')
    codes{end+1} = 'frozen_chain';
elseif strcmp(S.c_frozen,'unavailable') && grid_ok && st.chain_ok
    %'lp_unavailable' (no stored field) or 'lp_unusable' (wrong size, or a
    %nonfinite value): the reason of the lp record.
    codes{end+1} = ['sampler_diag_unavailable:' st.lp.reason];
end

S.available = ~any(strcmp({S.c_divergent,S.c_treedepth,S.c_ebfmi,S.c_frozen}, ...
    'unavailable'));
end

function C = local_contract(REL,s,nstrata)
%What the stored convergence record of stratum s says about structural
%constants. names: every Stan name the contract permits as a constant.
%zero_names: the subset whose contract value is known, namely the zeros proved
%for the program of analyses 15 and 16 in earlier results (value 0). A record that cannot be read
%leaves both lists empty, so nothing is excluded and every constant fails.
C = struct('available',false,'reason','','status','','names',{{}}, ...
    'zero_names',{{}},'zero_status','');
try
    if ~isfield(REL.out,'conv') || ~isstruct(REL.out.conv) || ...
            ~isscalar(REL.out.conv) || ~isfield(REL.out.conv,'data')
        C.reason = 'conv_data_absent';
        return
    end
    data = REL.out.conv.data;
    if ~iscell(data) || numel(data) ~= nstrata
        C.reason = 'conv_data_not_one_table_per_stratum';
        return
    end
    tbl = data{s};
    if ~iscell(tbl) || isempty(tbl)
        C.reason = 'conv_table_malformed';
        return
    end
    M = psyrat_diagnostic_metadata(tbl);
    if ischar(M.contract_status)
        C.status = M.contract_status;
    end
    if iscellstr(M.permitted_constants) %#ok<ISCLSTR>
        C.names = reshape(M.permitted_constants,1,[]);
    end
    if isfield(M,'gamma_difftrt_covariance_zeros')
        Z = M.gamma_difftrt_covariance_zeros;
        if isstruct(Z) && isscalar(Z) && isfield(Z,'status') && ischar(Z.status)
            C.zero_status = Z.status;
            if strcmp(Z.status,'assessed_structural_zeros') && ...
                    isfield(Z,'names') && iscellstr(Z.names) %#ok<ISCLSTR>
                C.zero_names = reshape(Z.names,1,[]);
            end
        end
    end
    C.available = true;
catch err
    C.available = false;
    C.reason = ['error:' local_id(err)];
    C.names = {};
    C.zero_names = {};
end
end

function L = local_lp(out,s,has_sd,st)
%Longest run of identical log-density values per chain, and where it
%starts. The frozen-stretch criterion of the sampler part reads
%longest_repeat_run (Ruling 2 of 2026-11-20; local_sampler); the other
%numbers are descriptive. Read from sampler_diag.lp (iterations by chains,
%in chain order: column c is chain c in sampling order, so each column is
%scanned on its own and no run crosses from one chain into the next). A
%result whose capture did not store that field, as every result captured
%before it was added, gives 'lp_unavailable', and the criterion is then
%unavailable. A run is counted by EXACT EQUALITY of the stored values,
%which are the numbers CmdStan printed, with a limited number of
%significant digits; rounding can join two distinct neighbors and cannot
%break a true run. That is why the policy's cutoff is as long as it is
%(psyrat_gamma_difftrt_policy, gate.lp_frozen_run_min).
L = struct('available',false,'reason','lp_unavailable', ...
    'longest_repeat_run',zeros(1,0),'run_start',zeros(1,0), ...
    'n_repeats',zeros(1,0),'n_in_runs',zeros(1,0), ...
    'niter',st.niter,'source','');
if st.chain_ok
    L.longest_repeat_run = nan(1,st.nchains);
    L.run_start = nan(1,st.nchains);
    L.n_repeats = nan(1,st.nchains);
    L.n_in_runs = nan(1,st.nchains);
end
if ~has_sd || ~st.chain_ok
    return
end
sd = out.sampler_diag{s};
if ~isstruct(sd) || ~isscalar(sd) || ~isfield(sd,'lp') || isempty(sd.lp)
    return
end
lp = sd.lp;
if ~isnumeric(lp) || ~isreal(lp) || ~isequal(size(lp),[st.niter st.nchains]) || ...
        any(~isfinite(lp(:)))
    L.reason = 'lp_unusable';
    return
end
for c = 1:st.nchains
    [L.longest_repeat_run(c),L.run_start(c),L.n_repeats(c),L.n_in_runs(c)] = ...
        local_runs(double(lp(:,c)));
end
L.available = true;
L.reason = '';
L.source = 'sampler_diag.lp';
end

function [longest,start,n_repeats,n_in_runs] = local_runs(v)
%Runs of consecutive, exactly equal values in the column v. A value that
%differs from the one before it starts a new run, and a run's length is the
%distance to the start of the next run.
%  longest    the largest run length (1 when no value repeats)
%  start      the iteration at which the first run of that length starts
%  n_repeats  iterations whose value equals the value before them: a run of
%             length L contributes L - 1, so this is the number of
%             iterations minus the number of runs
%  n_in_runs  iterations that lie in a run of length two or more: a run of
%             length L >= 2 contributes L
n = numel(v);
starts = find([true; v(2:n) ~= v(1:n - 1)]);
lengths = diff([starts; n + 1]);
[longest,k] = max(lengths);   %max returns the first of equal maxima
start = starts(k);
n_repeats = n - numel(starts);
n_in_runs = sum(lengths(lengths >= 2));
end

function rows = local_direct_rows(REL,s,is16,selection,P)
%Rows gated from their own stored draws: the sampled person-block
%correlations that no table row prints, and the three joint log-likelihood
%scalars. All are signed (Spec 3.2, "Signed quantities"; Ruling 1). None
%has a printed interval, so the endpoint rule does not apply to them; the
%would-be endpoints are computed with the summary's quantile expression at
%the selected width and recorded.
rows = repmat(local_row_template(),1,0);
edge = NaN;
ci = selection.CI;
if isnumeric(ci) && isscalar(ci) && isreal(ci) && isfinite(ci)
    edge = (1 - ci) / 2;   %the summary's own expression for the tail area
end

%(a) Person-block correlations. cor_id is draws-by-4-by-4; in chain order
%it is iterations-by-chains-by-4-by-4.
pairs = [1 4; 2 3];
if ~is16
    %The analysis-16 table prints cor_id[3,4] as rho_sigma1,sigma2. For an
    %analysis-15 result nothing prints it, and it is still sampled.
    pairs = [pairs; 3 4];
end
[xc,okc,whyc] = psyrat_gamma_difftrt_chainorder_field(REL.out,'cor_id',s);
shape_ok = okc && ndims(xc) == 4 && size(xc,3) == 4 && size(xc,4) == 4;
if okc && ~shape_ok
    whyc = 'unexpected_shape';
end
for k = 1:size(pairs,1)
    r = local_row_template();
    r.stan_name = sprintf('cor_id[%d,%d]',pairs(k,1),pairs(k,2));
    r.name = ['hyper.' r.stan_name];
    r.role = 'hyperparameter';
    r.is_hyperparameter = true;
    r.class = 'signed';
    r.profile = 'parameter';
    r.in15 = true;
    r.in16 = is16;
    r.gated = true;
    r.note = ['sampled correlation of the 4-by-4 person block that no ' ...
        'table row prints; gated from its stored draws'];
    if shape_ok
        r = local_diagnose_direct(r,xc(:,:,pairs(k,1),pairs(k,2)),edge,P);
    else
        r.detail = whyc;
    end
    rows(end+1) = r; %#ok<AGROW>
end

%(b) Joint log likelihood of the scores: total, event 1, event 2.
spec = {'loglik.joint','joint_log_lik',1,'joint_log_lik', ...
            'sum of loglik.event1 and loglik.event2'; ...
        'loglik.event1','joint_log_lik_event',1,'joint_log_lik_event[1]',''; ...
        'loglik.event2','joint_log_lik_event',2,'joint_log_lik_event[2]',''};
fetched = '';
x = [];
okx = false;
whyx = '';
for k = 1:size(spec,1)
    r = local_row_template();
    r.name = spec{k,1};
    r.stan_name = spec{k,4};
    r.role = 'log_lik';
    r.class = 'signed';
    r.profile = 'fit';
    r.in15 = true;
    r.in16 = is16;
    r.gated = true;
    r.note = spec{k,5};
    field = spec{k,2};
    if ~strcmp(field,fetched)
        %Each stored field is brought into chain order once (the two event
        %scalars are the two columns of one field).
        [x,okx,whyx] = psyrat_gamma_difftrt_chainorder_field(REL.out,field,s);
        fetched = field;
    end
    if ~okx
        %Prefer the capture's own reason (for example 'absent_in_program').
        rf = [field '_reason'];
        if local_has_entry(REL.out,rf,s) && ischar(REL.out.(rf){s}) && ...
                ~isempty(REL.out.(rf){s})
            whyx = REL.out.(rf){s};
        end
        r.detail = whyx;
    elseif ndims(x) > 3 || size(x,3) < spec{k,3}
        r.detail = 'unexpected_shape';
    else
        r = local_diagnose_direct(r,x(:,:,spec{k,3}),edge,P);
    end
    rows(end+1) = r; %#ok<AGROW>
end
end

function r = local_diagnose_direct(r,x,edge,P)
%Diagnostics of a directly gated quantity. x is iterations by chains.
thr = [NaN NaN];
try
    v = double(x(:));
    if isfinite(edge) && all(isfinite(v))
        %Two scalar-probability calls, the form the variance table uses.
        thr = [quantile(v,edge) quantile(v,1 - edge)];
    end
catch
    thr = [NaN NaN];
end
%The would-be endpoints are part of the record (the header promises them),
%although no criterion applies at them: nothing prints this interval.
r.thr_lower = thr(1);
r.thr_upper = thr(2);
r.printed_lower = false;
r.printed_upper = false;
r = local_diagnose(r,x,thr,P);
end

% =========================================================================
% Step 6: the records of one seam call for one stratum
% =========================================================================

function st = local_take_seam(st,REL,s,Q,qerr,c,kind,nstrata,is16,P)
%WHOSE REASON IS IT. The first call supplies everything both analyses
%need, so a problem in it is a problem of both gates. Calls 2 and later
%exist only to fetch the participant table at another coefficient kind, so
%a problem in them belongs to the gate of analysis 16 alone (local_add).
if ~isempty(qerr)
    st = local_add(st,c,{qerr});
    return
end
if ~isstruct(Q) || numel(Q) ~= nstrata
    %An early refusal (a bad setting, a foreign design) returns one element
    %that stands for every stratum.
    st = local_add(st,c,local_seam_reasons(Q));
    return
end
Qs = Q(s);
%The seam's verdict is honored in full: seam_ok must be true AND its list
%of reasons empty AND the element must be the one of this stratum.
seam_ok = islogical(Qs.seam_ok) && isscalar(Qs.seam_ok) && Qs.seam_ok && ...
    isempty(Qs.reasons);
if ~seam_ok
    %Spec 3.2: "a seam value that does not reproduce the printed number ...
    %makes the result unqualified". No diagnostic is computed from it. The
    %seam's own reasons are passed on by category.
    st = local_add(st,c,local_seam_reasons(Qs));
    return
end
if ~isequal(Qs.stratum,s)
    %An element that is in order but belongs to another stratum.
    st = local_add(st,c,{'seam_not_ok:stratum_mismatch'});
    return
end
if ~st.chain_ok
    return   %already unqualified: no chain order for this stratum
end
if ~isequal(Qs.ndraws,st.ndraws)
    st = local_add(st,c,{'chain_order_unavailable:seam_draw_count_differs_from_index'});
    return
end
if c == 1
    st.resolved = struct('ci',Qs.ci,'surface_target',Qs.surface_target, ...
        'obs_ev',Qs.obs_ev,'nocc',Qs.nocc,'z1',Qs.z1,'z2',Qs.z2);
end

qs = Qs.quantities;
names = {qs.name};
tags = {'CE','CS','CES'};
is_participant = strncmp(names,'participant.',numel('participant.'));
if c == 1
    %The first call supplies everything; later calls only their
    %participant table (the surface and the variance table do not depend on
    %the selected coefficient kind).
    take = true(1,numel(qs));
    [st.hyper,hreasons,st.kdim] = local_check_hyper(REL,s,qs,is16);
    st.reasons = [st.reasons, hreasons];
else
    take = is_participant;
end
idx = find(take);
%For the cost record: what this call returned and what of it is used.
st.nrecords = st.nrecords + numel(qs);
st.nrecords_used = st.nrecords_used + numel(idx);

%Chain order in blocks, so that the chain-ordered copy stays bounded.
ncol = max(1,floor(local_block_bytes() / (8 * st.ndraws)));
rows = repmat(local_row_template(),1,numel(idx));
for first = 1:ncol:numel(idx)
    last = min(numel(idx),first + ncol - 1);
    block = idx(first:last);
    M = nan(st.ndraws,numel(block));
    usable = false(1,numel(block));
    for j = 1:numel(block)
        x = qs(block(j)).draws;
        if isnumeric(x) && isreal(x) && isvector(x) && numel(x) == st.ndraws
            M(:,j) = double(x(:));
            usable(j) = true;
        end
    end
    %Stored order to chain order, with every check of the low-level
    %function: an available and verified index, the same stratum, and the b
    %draws the index was made from.
    [X,okx,whyx] = psyrat_gamma_difftrt_chainorder(M,st.index,st.binding);
    st.nblocks = st.nblocks + 1;
    if ~okx
        st = local_add(st,c,{['chain_order_unavailable:' whyx]});
    end
    for j = 1:numel(block)
        q = qs(block(j));
        r = local_describe(q,kind,tags,is16,st.hyper);
        if okx && usable(j)
            r = local_diagnose(r,X(:,:,j),[local_scalar(q.ll) local_scalar(q.ul)],P);
        else
            r.detail = 'no_usable_draw_vector';
        end
        rows(first + j - 1) = r;
    end
end
st.rows = [st.rows, rows];
st.seam_calls_ok = st.seam_calls_ok + 1;
if c == 1
    st.first_call_ok = true;
end
end

function st = local_add(st,c,reasons)
%Reasons of seam call c: of both gates for the first call, of the gate of
%analysis 16 alone for a later one (see local_take_seam).
if c > 1
    st.reasons16 = [st.reasons16, reasons];
else
    st.reasons = [st.reasons, reasons];
end
end

function reasons = local_seam_reasons(Q)
%'seam_not_ok:<category>' for each distinct category of the seam's reasons.
reasons = {};
try
    if isstruct(Q) && ~isempty(Q) && isfield(Q,'reasons') && iscellstr(Q(1).reasons) %#ok<ISCLSTR>
        cats = local_codes(Q(1).reasons);
        cats = local_unique(cats);
        for k = 1:numel(cats)
            reasons{end+1} = ['seam_not_ok:' cats{k}]; %#ok<AGROW>
        end
    end
catch
    reasons = {};
end
if isempty(reasons)
    reasons = {'seam_not_ok:no_reason_given'};
end
end

function r = local_describe(q,kind,tags,is16,hyper)
%Identity of one seam record as a row of the gate: its name, class, profile
%and its place in the two gated sets.
r = local_row_template();
r.seam_name = q.name;
r.name = q.name;
if ischar(q.class)
    r.class = q.class;
end
if ischar(q.profile)
    r.profile = q.profile;
end
r.reltype = local_scalar(q.reltype);
r.pt = local_scalar(q.pt);
r.thr_lower = local_scalar(q.ll);
r.thr_upper = local_scalar(q.ul);
has = false(1,3);
if islogical(q.has_printed) && numel(q.has_printed) == 3
    has = reshape(q.has_printed,1,3);
end
%An endpoint is "printed" when the summary stores a number for it.
r.printed_lower = has(2);
r.printed_upper = has(3);

nsige = numel('.sige');
if strncmp(q.name,'participant.',numel('participant.'))
    %Analysis 16 only (Spec 3.2, "Gated set", fourth item). The seam names a
    %participant row without its coefficient type; the gate adds it.
    r.role = 'participant';
    r.in15 = false;
    r.in16 = is16;
    r.gated = true;
    r.reltype = kind;
    lastdot = find(q.name == '.',1,'last');
    idstr = r.profile(numel('participant:') + 1:end);
    r.name = ['participant.' tags{kind} '.' idstr '.' q.name(lastdot + 1:end)];
elseif strcmp(r.profile,'table')
    r.role = 'varcomp';
    r.in15 = true;
    r.in16 = is16;
    r.gated = true;
    %A row that is a sampled hyperparameter carries its Stan name.
    for k = 1:numel(hyper)
        if strcmp(hyper(k).gated_as,q.name)
            r.stan_name = hyper(k).stan_name;
            r.is_hyperparameter = true;
        end
    end
    if strcmp(q.name,'varcomp.sigma_1(0)')
        r.note = 'exp of varcomp.logsigma_1(0): the same parameter, b_sigma[1], on another scale';
    elseif strcmp(q.name,'varcomp.sigma_2(0)')
        r.note = 'exp of varcomp.logsigma_2(0): the same parameter, b_sigma[2], on another scale';
    end
elseif strncmp(q.name,'surface.',numel('surface.')) && numel(q.name) > nsige && ...
        strcmp(q.name(end - nsige + 1:end),'.sige')
    %Stored as sige_pt and printed nowhere: recorded, not gated.
    r.role = 'surface_residual_sd';
    r.gated = false;
    r.note = 'stored by the summary as sige_pt and printed nowhere: recorded, not gated';
elseif strncmp(q.name,'surface.',numel('surface.'))
    r.role = 'surface';
    r.in15 = true;
    r.in16 = is16;
    r.gated = true;
else
    %A record of a kind this gate does not know is gated in both sets, so
    %that an addition to the seam cannot go unassessed.
    r.role = 'unknown';
    r.in15 = true;
    r.in16 = is16;
    r.gated = true;
end
end

function r = local_diagnose(r,x,thr,P)
%Monte Carlo diagnostics of one quantity. x is iterations by chains in
%sampling order; thr holds the two interval endpoints at full precision.
%The right-tail k is requested only for a positive quantity (Spec 3.2:
%the tail rule belongs to that class alone).
tail = 'none';
if strcmp(r.class,'positive')
    tail = P.gate.positive.khat_tail;
end
if ~(isnumeric(thr) && isreal(thr) && numel(thr) == 2)
    thr = [NaN NaN];
end
try
    d = psyrat_mcmc_precision(x,'thresholds',thr,'tail',tail);
catch err
    r.kernel_status = 'error';
    r.detail = ['building_block_error:precision:' local_id(err)];
    return
end
r.draws_available = true;
r.mean = d.mean;
r.sd = d.sd;
r.rhat = d.rhat;
r.ess_bulk = d.ess_bulk;
r.ess_tail = d.ess_tail;
r.ess_mean = d.ess_mean;
r.mcse_mean = d.mcse_mean;
if numel(d.ess_at) == 2
    r.ess_lower = d.ess_at(1);
    r.ess_upper = d.ess_at(2);
end
r.khat = d.khat;
r.top1_share = d.top1_share;
r.longest_repeat_run = d.longest_repeat_run;
r.kernel_status = d.status;
r.kernel_reasons = d.reasons;
%A short signature of the chain-ordered draws, used only to mark rows
%whose draws are identical (column same_draws_as).
r.signature = [x(1), x(ceil(numel(x) / 2)), x(end), sum(x(:))];
end

function [H,reasons,kdim] = local_check_hyper(REL,s,qs,is16)
%Every sampled hyperparameter with the row that gates it, and the check
%that a row said to be a parameter IS that parameter: its draws must equal
%the stored draws of the parameter element for element.
reasons = {};
kdim = 0;
[bd,why] = local_stored(REL.out,'b_dim',s);
if isempty(why) && ismatrix(bd) && size(bd,2) >= 2 && mod(size(bd,2),2) == 0
    kdim = size(bd,2);   %two columns (the two events) per moderator term
else
    reasons{end+1} = 'gated_set_incomplete:b_dim';
end
map = local_hyper_map(kdim,is16);
%verified says that the check named in 'check' succeeded:
%  'row_equals_stored_field'  (via 'varcomp_row') the draws of the table
%                             row equal the stored draws of the parameter,
%                             element for element;
%  'stored_draws_read'        (via 'stored_draws') the parameter's own
%                             stored draws were read and diagnosed. Nothing
%                             is compared, because the row IS those draws.
H = repmat(struct('stan_name','','sampled_as','','gated_as','','via','', ...
    'check','','verified',false,'detail',''),1,size(map,1));
names = {qs.name};
cache = struct();
for k = 1:size(map,1)
    h = H(k);
    h.stan_name = map{k,1};
    h.sampled_as = map{k,2};
    h.gated_as = map{k,5};
    field = map{k,3};
    index = map{k,4};
    if strncmp(h.gated_as,'hyper.',numel('hyper.'))
        %Gated from its stored draws by local_direct_rows; local_finalize
        %confirms that the row exists and has draws.
        h.via = 'stored_draws';
        h.check = 'stored_draws_read';
        H(k) = h;
        continue
    end
    h.via = 'varcomp_row';
    h.check = 'row_equals_stored_field';
    hit = find(strcmp(names,h.gated_as));
    if numel(hit) ~= 1
        h.detail = 'row_absent_or_duplicated';
        reasons{end+1} = ['gated_set_incomplete:' h.stan_name]; %#ok<AGROW>
        H(k) = h;
        continue
    end
    if ~isfield(cache,field)
        [A,why] = local_stored(REL.out,field,s);
        cache.(field) = struct('A',A,'why',why);
    end
    A = cache.(field).A;
    col = [];
    if isempty(cache.(field).why)
        if numel(index) == 2
            if ndims(A) == 3 && size(A,2) >= index(1) && size(A,3) >= index(2)
                col = A(:,index(1),index(2));
            end
        elseif ismatrix(A) && size(A,2) >= index
            col = A(:,index);
        end
    end
    x = qs(hit).draws;
    if ~isempty(col) && isnumeric(x) && isequaln(double(x(:)),double(col(:)))
        h.verified = true;
    else
        h.detail = 'row_draws_differ_from_stored_parameter';
        reasons{end+1} = ['hyperparameter_row_mismatch:' h.stan_name]; %#ok<AGROW>
    end
    H(k) = h;
end
end

function map = local_hyper_map(kdim,is16)
%THE SAMPLED HYPERPARAMETERS of the emitted program and where each is
%gated. Columns: Stan name as reported; what the sampler holds; the
%REL.out field; the column (or [row column] of cor_id); the gate row.
%Source: the parameters and generated quantities blocks of
%tests/golden/stan/dynrel_gamma_ls_diff_sserr_trt_onefacet.stan, and
%local_gamma_difftrt_varcomp_table_ls and local_subj_scale_varcomp_gamma in
%psyrat_dynrel_summary.m for the rows. Facet tags of the rows: p person,
%sigma person log residual SD, i trial, o occasion, pt trial x person,
%po occasion x person, io trial x occasion. A result saved before 2026-12-25
%comes from a program that drew all coefficients in generated quantities; the
%words below describe the present program, and no number depends on them.
unit = @(f,k) sprintf('%s_unit[%d] times the fixed data scale %s_scale[%d]',f,k,f,k);
chol4 = 'L_id, the Cholesky factor of the 4-by-4 person correlation matrix';
drawn = 'drawn in generated quantities from its conditional distribution given the sampled population means';
coef = 'a function of the sampled coordinates';
map = cell(0,5);
%Fourteen SDs.
sds = {'sd_id',1,'s_p,1'; 'sd_id',2,'s_p,2'; 'sd_id',3,'s_sigma,1'; 'sd_id',4,'s_sigma,2'; ...
    'sd_trl',1,'s_i,1'; 'sd_trl',2,'s_i,2'; 'sd_occ',1,'s_o,1'; 'sd_occ',2,'s_o,2'; ...
    'sd_tid',1,'s_pt,1'; 'sd_tid',2,'s_pt,2'; 'sd_oid',1,'s_po,1'; 'sd_oid',2,'s_po,2'; ...
    'sd_to',1,'s_io,1'; 'sd_to',2,'s_io,2'};
for k = 1:size(sds,1)
    map(end+1,:) = {sprintf('%s[%d]',sds{k,1},sds{k,2}),unit(sds{k,1},sds{k,2}), ...
        sds{k,1},sds{k,2},['varcomp.' sds{k,3}]}; %#ok<AGROW>
end
%Six correlations of the person block.
map(end+1,:) = {'cor_id[1,2]',chol4,'cor_id',[1 2],'varcomp.rho_p'};
map(end+1,:) = {'cor_id[1,3]',chol4,'cor_id',[1 3],'varcomp.rho_ps,1'};
map(end+1,:) = {'cor_id[2,4]',chol4,'cor_id',[2 4],'varcomp.rho_ps,2'};
map(end+1,:) = {'cor_id[1,4]',chol4,'cor_id',[1 4],'hyper.cor_id[1,4]'};
map(end+1,:) = {'cor_id[2,3]',chol4,'cor_id',[2 3],'hyper.cor_id[2,3]'};
if is16
    map(end+1,:) = {'cor_id[3,4]',chol4,'cor_id',[3 4],'varcomp.rho_sigma1,sigma2'};
else
    map(end+1,:) = {'cor_id[3,4]',chol4,'cor_id',[3 4],'hyper.cor_id[3,4]'};
end
%Five correlations of the two-event facet blocks.
cors = {'cor_t','L_trl','rho_i'; 'cor_o','L_occ','rho_o'; 'cor_pt','L_tid','rho_pt'; ...
    'cor_po','L_oid','rho_po'; 'cor_ot','L_to','rho_io'};
for k = 1:size(cors,1)
    map(end+1,:) = {cors{k,1}, ...
        [cors{k,2} ', the Cholesky factor of a 2-by-2 correlation matrix'], ...
        cors{k,1},1,['varcomp.' cors{k,3}]}; %#ok<AGROW>
end
%Four intercepts.
map(end+1,:) = {'b[1]',drawn,'b',1,'varcomp.alpha_1(0)'};
map(end+1,:) = {'b[2]',drawn,'b',2,'varcomp.alpha_2(0)'};
map(end+1,:) = {'b_sigma[1]',coef,'b_sigma',1,'varcomp.logsigma_1(0)'};
map(end+1,:) = {'b_sigma[2]',coef,'b_sigma',2,'varcomp.logsigma_2(0)'};
%Slopes: columns 2j-1 and 2j of b_dim are events 1 and 2 of moderator term j.
for j = 1:kdim / 2
    map(end+1,:) = {sprintf('b_dim[%d]',2*j - 1),coef,'b_dim',2*j - 1, ...
        sprintf('varcomp.b_dim,1_%d',j)}; %#ok<AGROW>
    map(end+1,:) = {sprintf('b_dim[%d]',2*j),coef,'b_dim',2*j, ...
        sprintf('varcomp.b_dim,2_%d',j)}; %#ok<AGROW>
end
for j = 1:kdim / 2
    map(end+1,:) = {sprintf('b_sigma_dim[%d]',2*j - 1),coef,'b_sigma_dim',2*j - 1, ...
        sprintf('varcomp.b_sigma_dim,1_%d',j)}; %#ok<AGROW>
    map(end+1,:) = {sprintf('b_sigma_dim[%d]',2*j),coef,'b_sigma_dim',2*j, ...
        sprintf('varcomp.b_sigma_dim,2_%d',j)}; %#ok<AGROW>
end
end

function names = local_surface_names(ndim)
%EVERY surface quantity the gate requires (Spec 3.2, "Gated set", second
%item): for each of the three coefficient kinds, G, D and both ICCs at the
%reference profile and at EVERY corner of the moderator grid. The seam
%names the corners corner_<a> with one moderator and corner_<a><c> with
%two, a and c being 1 for the first node of an axis and 2 for the last, so
%there are two corners with one moderator and four with two.
if ndim == 1
    profiles = {'reference','corner_1','corner_2'};
else
    profiles = {'reference','corner_11','corner_12','corner_21','corner_22'};
end
tags = {'CE','CS','CES'};
quantities = {'G','D','ICCg','ICCd'};
names = cell(1,0);
for t = 1:numel(tags)
    for p = 1:numel(profiles)
        for m = 1:numel(quantities)
            names{end+1} = sprintf('surface.%s.%s.%s', ...
                tags{t},profiles{p},quantities{m}); %#ok<AGROW>
        end
    end
end
end

% =========================================================================
% Step 8: criteria and the gates of one stratum
% =========================================================================

function out = local_finalize(st,s,is16,ncall,kinds,forced,REL,P,symbols,table_reason)
out = local_empty_stratum();
out.stratum = s;
out.label = st.label;
out.ndraws = st.ndraws;
out.niter = st.niter;
out.nchains = st.nchains;
out.sampler = st.sampler;
out.contract = st.contract;
out.resolved = st.resolved;
out.lp = st.lp;

%Two lists of stratum-level reasons. 'reasons' concerns both gates.
%'reasons16' holds what only the gate of analysis 16 can be blamed for: a
%seam or chain-order failure in the second or third coefficient-kind call
%(collected in local_take_seam), an incomplete participant set, and a
%duplicated participant row name.
reasons = [st.reasons, forced];
reasons16 = st.reasons16;
S = struct('checked',false,'ndim',NaN,'surface_missing',{{}}, ...
    'varcomp_missing',{{}},'varcomp_extra',{{}}, ...
    'varcomp_rows_min',NaN,'varcomp_rows_table',NaN, ...
    'participants_expected',NaN,'participants_found',zeros(1,0));

%COMPLETENESS OF THE GATED SET (Spec 3.2, "Gated set"), checked as soon as
%the first seam call delivered.
H = st.hyper;
if st.chain_ok && st.first_call_ok
    S.checked = true;
    rownames = {st.rows.name};
    roles = {st.rows.role};

    %(1) Every sampled hyperparameter that is gated from its stored draws
    %has its row, and the row has draws.
    for k = 1:numel(H)
        if strcmp(H(k).via,'stored_draws')
            hit = find(strcmp(rownames,H(k).gated_as));
            if numel(hit) == 1
                H(k).verified = st.rows(hit).draws_available;
                if ~H(k).verified
                    H(k).detail = 'stored_draws_unavailable';
                end
            else
                H(k).detail = 'row_absent_or_duplicated';
                reasons{end+1} = ['gated_set_incomplete:' H(k).stan_name]; %#ok<AGROW>
            end
        end
    end
    if isempty(H)
        reasons{end+1} = 'gated_set_incomplete:hyperparameters';
    end

    %(2) The surface: the reference profile and every corner, for each
    %coefficient kind. The number of moderators is REL.ndim, and it must
    %agree with the width of the stored slopes (two columns per moderator
    %term: one term with one moderator, three with two).
    ndim = NaN;
    if isfield(REL,'ndim') && isnumeric(REL.ndim) && isscalar(REL.ndim) && ...
            any(REL.ndim == [1 2])
        ndim = double(REL.ndim);
    end
    from_slopes = NaN;
    if st.kdim == 2
        from_slopes = 1;
    elseif st.kdim == 2 * 3
        from_slopes = 2;
    end
    if isnan(ndim) || isnan(from_slopes) || ndim ~= from_slopes
        reasons{end+1} = 'gated_set_incomplete:moderator_count';
    else
        S.ndim = ndim;
        S.surface_missing = setdiff(local_surface_names(ndim), ...
            rownames(strcmp(roles,'surface')),'stable');
        if ~isempty(S.surface_missing)
            reasons{end+1} = 'gated_set_incomplete:surface';
        end
    end

    %(3) The variance table: the gated rows must be, name for name, the
    %rows of the table the summary returns for this result. The expected
    %rows are therefore read from the summary (local_run, step 7), not from
    %a count written into this file, which a changed table would outdate.
    if ~isempty(table_reason)
        reasons{end+1} = table_reason;
    elseif ~iscellstr(symbols) || isempty(symbols) || ...
            numel(unique(symbols)) ~= numel(symbols) %#ok<ISCLSTR>
        reasons{end+1} = 'gated_set_incomplete:varcomp_table_unreadable';
    else
        expected = strcat('varcomp.',reshape(symbols,1,[]));
        found = rownames(strcmp(roles,'varcomp'));
        S.varcomp_missing = setdiff(expected,found,'stable');
        S.varcomp_extra = setdiff(found,expected,'stable');
        if ~isempty(S.varcomp_missing) || ~isempty(S.varcomp_extra) || ...
                numel(found) ~= numel(expected)
            reasons{end+1} = 'gated_set_incomplete:varcomp_rows';
        end
        %The comparison above takes its expected rows from the summary. A
        %lower bound that does not: the number of rows the design implies,
        %from the stored slopes and the analysis (local_varcomp_rows_min).
        S.varcomp_rows_table = numel(symbols);
        S.varcomp_rows_min = local_varcomp_rows_min(st.kdim,is16);
        if ~(S.varcomp_rows_table >= S.varcomp_rows_min)
            %Positive form: an unreadable slope width gives NaN and fails.
            reasons{end+1} = 'gated_set_incomplete:varcomp_fewer_rows_than_design';
        end
    end

    %(4) Row names are unique. A duplicate among the participant rows
    %belongs to analysis 16 alone.
    is_part = strcmp(roles,'participant');
    if numel(unique(rownames(~is_part))) ~= nnz(~is_part)
        reasons{end+1} = 'gated_set_incomplete:duplicate_row_name';
    end
    if numel(unique(rownames(is_part))) ~= nnz(is_part)
        reasons16{end+1} = 'gated_set_incomplete:duplicate_participant_row_name';
    end

    %(5) Analysis 16: "the participant table ... for every participant".
    %The number of participants is the design count the capture read from
    %the Stan data (gamma_difftrt_design.NSUB), which does not come from
    %the participant table itself. Each requested coefficient kind must
    %hold six rows for each of that many distinct participants. Checked
    %only when every call delivered; a failed call is already on record.
    if is16 && st.seam_calls_ok == ncall
        nsub = NaN;
        if local_has_entry(REL.out,'gamma_difftrt_design',s)
            D = REL.out.gamma_difftrt_design{s};
            if isstruct(D) && isscalar(D) && isfield(D,'available') && ...
                    local_is_true(D.available) && isfield(D,'NSUB') && ...
                    isfinite(local_scalar(D.NSUB)) && D.NSUB >= 1
                nsub = double(D.NSUB);
            end
        end
        S.participants_expected = nsub;
        S.participants_found = nan(1,numel(kinds));
        part_kind = local_num(st.rows,'reltype');
        profiles = {st.rows.profile};
        complete = isfinite(nsub);
        for k = 1:numel(kinds)
            mine = is_part & part_kind == kinds(k);
            S.participants_found(k) = numel(unique(profiles(mine)));
            complete = complete && nnz(mine) == local_participant_rows() * nsub && ...
                S.participants_found(k) == nsub;
        end
        if ~isfinite(nsub)
            reasons16{end+1} = 'gated_set_incomplete:participant_design_count_unavailable';
        elseif ~complete
            reasons16{end+1} = 'gated_set_incomplete:participants';
        end
    end
end
out.hyperparameters = H;
out.gated_set = S;
reasons = local_unique(reasons);
reasons16 = local_unique(reasons16);
out.reasons = reasons;
out.reasons16 = reasons16;

%Criteria of every row, then the two gates.
rows = local_evaluate(st.rows,st.contract,st.ndraws,P);
rows = local_mark_same_draws(rows);
out.quantities = local_table(rows);

in15 = false(1,numel(rows));
in16 = false(1,numel(rows));
if ~isempty(rows)
    in15 = [rows.in15];
    in16 = [rows.in16];
end
%The gate of analysis 15 sees the common reasons only; the gate of
%analysis 16 sees both lists.
out.analysis15 = local_analysis(rows,in15,st,reasons,s,P);
if is16
    out.analysis16 = local_analysis(rows,in15 | in16,st, ...
        local_unique([reasons, reasons16]),s,P);
end
end

function n = local_varcomp_rows_min(kdim,is16)
%The smallest number of rows the variance-component table of a Gamma 15/16
%result can have, from the design alone: 60 + 4 * (moderator terms) + 1 for
%analysis 16. Source: local_gamma_difftrt_varcomp_table_ls and
%local_subj_scale_varcomp_gamma in psyrat_dynrel_summary.m (see COMPLETENESS
%in the header for the count of each group). kdim is the width of the
%stored slopes b_dim, two columns (the two events) per moderator term. NaN
%when that width is not a positive even number.
n = NaN;
if isfinite(kdim) && kdim >= 2 && mod(kdim,2) == 0
    facets = 6 * 4;          %difference variance, two event variances, covariance
    residual = 8;            %R_1, R_2, Q_1, Q_2, two residual variances, the
                             %highest-order covariance, the residual difference
    intercepts = 6;          %alpha_k(0), logsigma_k(0), sigma_k(0)
    sds = 14;                %s_X,k
    correlations = 8;        %rho_p, rho_ps,1, rho_ps,2 and the five facet rho
    slopes = 4 * (kdim / 2); %b_dim and b_sigma_dim, two events, per term
    n = facets + residual + intercepts + sds + correlations + slopes + double(is16);
end
end

function n = local_participant_rows()
%Rows per participant: G, D, ICCg, ICCd, SEMg, SEMd.
n = 6;
end

function rows = local_evaluate(rows,contract,ndraws,P)
%Every criterion for every row, in the positive form (see the header), and
%from them each row's reasons and outcome.
K = numel(rows);
if K == 0
    return
end
cls = {rows.class};
isB = strcmp(cls,'bounded');
isP = strcmp(cls,'positive');
isS = strcmp(cls,'signed');
every = true(1,K);

mu = local_num(rows,'mean');
sd = local_num(rows,'sd');
rhat = local_num(rows,'rhat');
bulk = local_num(rows,'ess_bulk');
tailess = local_num(rows,'ess_tail');
essmean = local_num(rows,'ess_mean');
mcse = local_num(rows,'mcse_mean');
elo = local_num(rows,'ess_lower');
ehi = local_num(rows,'ess_upper');
khat = local_num(rows,'khat');
plo = [rows.printed_lower];
phi = [rows.printed_upper];

%Part 1, for every quantity whatever its class (Spec 3.2, "Part 1").
C = struct();
C.c_rhat = local_judge(isfinite(rhat),rhat < P.gate.rhat_max,every);
C.c_ess_bulk = local_judge(isfinite(bulk),bulk >= P.gate.ess_bulk_min,every);
C.c_ess_tail = local_judge(isfinite(tailess),tailess >= P.gate.ess_tail_min,every);

%Part 2, bounded: absolute standard error (Spec 3.2, "Bounded coefficients").
C.c_mcse_abs = local_judge(isfinite(mcse), ...
    mcse <= P.gate.bounded.mcse_abs_max,isB);

%Part 2, positive, item 2: the standard error against the tolerance times
%the absolute mean. A product, so a mean of zero divides nothing.
C.c_mcse_rel_mean = local_judge(isfinite(mcse) & isfinite(mu), ...
    mcse <= P.gate.positive.mcse_rel_mean_max .* abs(mu),isP);

%Part 2, positive (item 2) and signed: the standard error against the
%tolerance times the posterior SD. Each class reads its own tolerance.
tol_sd = nan(1,K);
tol_sd(isP) = P.gate.positive.mcse_rel_sd_max;
tol_sd(isS) = P.gate.signed.mcse_rel_sd_max;
C.c_mcse_rel_sd = local_judge(isfinite(mcse) & isfinite(sd), ...
    mcse <= tol_sd .* sd,isP | isS);

%Part 2, positive (item 3) and signed: indicator effective sample size at
%each PRINTED endpoint.
ess_min = nan(1,K);
ess_min(isP) = P.gate.positive.ess_endpoint_min;
ess_min(isS) = P.gate.signed.ess_endpoint_min;
C.c_ess_lower = local_judge(isfinite(elo),elo >= ess_min,(isP | isS) & plo);
C.c_ess_upper = local_judge(isfinite(ehi),ehi >= ess_min,(isP | isS) & phi);

%Part 2, positive, item 4: the estimated right-tail k. "k below [the
%maximum] is required", so an unavailable k never passes.
C.c_khat = local_judge(isfinite(khat),khat < P.gate.positive.khat_max,isP);

%Efficiency notice (not a gate): which effective sample size is the
%policy's, provisionally. Positive form again, so that an unavailable
%value counts as below the fraction.
switch P.efficiency_notice.ess_kind
    case 'bulk'
        ess_notice = bulk;
    case 'tail'
        ess_notice = tailess;
    case 'mean'
        ess_notice = essmean;
    otherwise
        error('psyrat:gammaDiffTrtGate:policy', ...
            'efficiency_notice.ess_kind must be bulk, tail or mean.');
end
efficient = ess_notice >= P.efficiency_notice.fraction_min * ndraws;

crit = local_criteria();
%The failure codes of the two relative standard-error rules, for the
%descriptive what-if record (taken from the criterion list above, so that
%the names exist in one place).
mcse_codes = [crit(strcmp(crit(:,1),'c_mcse_rel_mean'),2); ...
    crit(strcmp(crit(:,1),'c_mcse_rel_sd'),2)]';
for k = 1:K
    r = rows(k);
    for c = 1:size(crit,1)
        r.(crit{c,1}) = C.(crit{c,1}){k};
    end
    reasons = {};
    excluded = false;
    kr = r.kernel_reasons;
    constant = any(strcmp(kr,'constant_draws'));
    named = ~isempty(r.stan_name) && contract.available && ...
        any(strcmp(contract.names,r.stan_name));

    if ~r.gated
        r.outcome = 'not_gated';
        r.reason = '';
        rows(k) = r;
        continue
    end

    %Structural constants (Spec 3.2, "Structural constants").
    if named
        if ~any(strcmp(contract.zero_names,r.stan_name))
            %Named, but the fit's record holds no value to check against.
            reasons{end+1} = 'structural_constant_value_unavailable'; %#ok<AGROW>
        elseif constant && r.mean == 0
            %A proved zero, and every stored draw equals zero exactly.
            excluded = true;
        else
            reasons{end+1} = 'structural_constant_value_mismatch'; %#ok<AGROW>
        end
    end

    if excluded
        for c = 1:size(crit,1)
            r.(crit{c,1}) = 'not_applicable';
        end
        r.outcome = 'excluded';
        r.exclusion = 'structural constant (contract)';
        r.reason = '';
        rows(k) = r;
        continue
    end

    %RULING 1 OF 2026-11-20: A TAIL-K CROSSING DISQUALIFIES THE QUANTITY
    %ONLY. The codes on the policy's list gate.mean_not_certified_reasons
    %(the two codes of the tail-k criterion: an estimated k at or above the
    %maximum, and a k that could not be estimated) MARK the mean of a
    %quantity as not certified. They are never failure reasons. They are
    %collected here for every gated row, the failed ones included, so that
    %the record keeps every crossing (column not_certified). tolerated(c)
    %says that criterion c is not met and that its code is such a mark.
    marks = {};
    tolerated = false(1,size(crit,1));
    for c = 1:size(crit,1)
        code = '';
        if strcmp(r.(crit{c,1}),'failed')
            code = crit{c,2};
        elseif strcmp(r.(crit{c,1}),'unavailable')
            code = crit{c,3};
        end
        if ~isempty(code) && any(strcmp(P.gate.mean_not_certified_reasons,code))
            marks{end+1} = code; %#ok<AGROW>
            tolerated(c) = true;
        end
    end
    marks = local_unique(marks);

    if ~r.draws_available
        if strcmp(r.kernel_status,'error')
            reasons{end+1} = 'building_block_error'; %#ok<AGROW>
        else
            reasons{end+1} = 'draws_unavailable'; %#ok<AGROW>
        end
    elseif strcmp(r.kernel_status,'unavailable')
        %A precondition of the diagnostics failed: report the cause, not
        %the nine unavailable criteria that follow from it.
        if any(strcmp(kr,'nonfinite_draws'))
            reasons{end+1} = 'nonfinite_draws'; %#ok<AGROW>
        end
        if constant && ~named
            reasons{end+1} = 'constant_not_in_contract'; %#ok<AGROW>
        end
        if any(strcmp(kr,'constant_chain'))
            reasons{end+1} = 'constant_chain'; %#ok<AGROW>
        end
        if any(ismember(kr,{'too_few_draws','single_chain','invalid_input'})) || ...
                isempty(reasons)
            reasons{end+1} = 'precision_unavailable'; %#ok<AGROW>
        end
    else
        for c = 1:size(crit,1)
            if tolerated(c)
                continue   %a mark, recorded above; not a failure reason
            end
            value = r.(crit{c,1});
            if strcmp(value,'failed')
                reasons{end+1} = crit{c,2}; %#ok<AGROW>
            elseif strcmp(value,'unavailable')
                reasons{end+1} = crit{c,3}; %#ok<AGROW>
            end
        end
    end
    if ~(isB(k) || isP(k) || isS(k))
        reasons{end+1} = 'class_unknown'; %#ok<AGROW>
    end
    reasons = local_unique(reasons);

    %THREE OUTCOMES OF A GATED ROW THAT IS NOT EXCLUDED.
    %  'passed'              Part 1 passed, every other criterion passed or
    %                        does not apply, and nothing else was recorded
    %                        against the row.
    %  'mean_not_certified'  the same, except that the tail-k criterion is
    %                        not met (a mark, above). The row does not fail
    %                        the gate, and its mean is not certified. The
    %                        endpoint criteria were required of it like of
    %                        any other row, so its interval endpoints are
    %                        certified (header, READINGS, 12).
    %  'failed'              anything else. A row with a mark AND a real
    %                        failure is failed, for the real failure only.
    values = cell(1,size(crit,1));
    for c = 1:size(crit,1)
        values{c} = r.(crit{c,1});
    end
    part1 = all(strcmp(values(1:3),'passed'));
    rest = all(ismember(values,{'passed','not_applicable'}) | tolerated);
    if part1 && rest && isempty(reasons)
        if isempty(marks)
            r.outcome = 'passed';
        else
            r.outcome = 'mean_not_certified';
        end
    else
        r.outcome = 'failed';
        if isempty(reasons)
            reasons = {'precision_unavailable'};
        end
    end
    r.reason_list = reasons;
    r.reason = strjoin(reasons,';');
    r.not_certified = strjoin(marks,';');
    %In the state 'mean_not_certified' through an ESTIMATED k (a crossing),
    %as opposed to a k that could not be estimated.
    r.tail_only = strcmp(r.outcome,'mean_not_certified') && isequal(marks,{'khat_high'});
    %DESCRIPTIVE ONLY, set after the outcome and read by nothing that
    %decides (header, whatif_not_a_criterion): the row FAILED, its tail-k
    %rule is unmet, and it has no failure reason other than the two
    %relative standard-error rules.
    r.whatif_mcse_only = strcmp(r.outcome,'failed') && ~isempty(marks) && ...
        ~isempty(reasons) && all(ismember(reasons,mcse_codes));
    r.efficiency_notice = ~efficient(k);
    rows(k) = r;
end
end

function crit = local_criteria()
%Criterion column, its failure code, its unavailable code.
crit = { ...
    'c_rhat',          'rhat_high',          'rhat_unavailable'; ...
    'c_ess_bulk',      'ess_bulk_low',       'ess_bulk_unavailable'; ...
    'c_ess_tail',      'ess_tail_low',       'ess_tail_unavailable'; ...
    'c_mcse_abs',      'mcse_abs_high',      'mcse_unavailable'; ...
    'c_mcse_rel_mean', 'mcse_rel_mean_high', 'mcse_unavailable'; ...
    'c_mcse_rel_sd',   'mcse_rel_sd_high',   'mcse_unavailable'; ...
    'c_ess_lower',     'ess_endpoint_low',   'ess_endpoint_unavailable'; ...
    'c_ess_upper',     'ess_endpoint_low',   'ess_endpoint_unavailable'; ...
    'c_khat',          'khat_high',          'khat_unavailable'};
end

function out = local_judge(available,ok,applies)
%Outcome of one criterion for every row. 'passed' needs BOTH a finite
%input and a true positive-form comparison; a NaN input makes the
%comparison false as well, so it cannot pass on either count.
out = repmat({'not_applicable'},1,numel(applies));
out(applies & available & ok) = {'passed'};
out(applies & available & ~ok) = {'failed'};
out(applies & ~available) = {'unavailable'};
end

function text = local_outcome(available,ok)
%Scalar form of local_judge for the sampler criteria.
if available && ok
    text = 'passed';
elseif available
    text = 'failed';
else
    text = 'unavailable';
end
end

function rows = local_mark_same_draws(rows)
%Mark gated rows whose draws are identical to those of an earlier gated
%row: equal first, middle and last value and equal sum in chain order.
K = numel(rows);
if K < 2
    return
end
sig = nan(K,4);
for k = 1:K
    if rows(k).gated && rows(k).draws_available && numel(rows(k).signature) == 4
        sig(k,:) = rows(k).signature;
    end
end
usable = find(all(isfinite(sig),2));
if numel(usable) < 2
    return
end
[~,first,group] = unique(sig(usable,:),'rows','stable');
for j = 1:numel(usable)
    leader = usable(first(group(j)));
    if leader ~= usable(j)
        rows(usable(j)).same_draws_as = rows(leader).name;
    end
end
end

function A = local_analysis(rows,inset,st,stratum_reasons,s,P)
%The gate of one analysis for one stratum. inset marks the rows of the
%analysis's gated set.
A = local_empty_analysis();
A.applicable = true;
K = numel(rows);
gated = false(1,K);
outcome = cell(1,K);
names = cell(1,K);
if K > 0
    gated = [rows.gated];
    outcome = {rows.outcome};
    names = {rows.name};
end
inside = inset & gated;
failed = inside & strcmp(outcome,'failed');
excluded = inside & strcmp(outcome,'excluded');
passed_row = inside & strcmp(outcome,'passed');
%Rows that meet every criterion but the tail-k rule (Ruling 1 of
%2026-11-20). They do not fail the gate, and they are counted and listed.
uncertified = inside & strcmp(outcome,'mean_not_certified');

row_reasons = {};
for k = find(failed)
    row_reasons = [row_reasons, rows(k).reason_list]; %#ok<AGROW>
end
reasons = local_unique([stratum_reasons, st.sampler_codes, local_unique(row_reasons)]);

sampler_ok = strcmp(st.sampler.c_divergent,'passed') && ...
    strcmp(st.sampler.c_treedepth,'passed') && strcmp(st.sampler.c_ebfmi,'passed') && ...
    strcmp(st.sampler.c_frozen,'passed');
A.evaluable = isempty(stratum_reasons) && st.chain_ok && st.sampler.available;

%PASS RULE (Spec 3.2, as amended by Ruling 1 of 2026-11-20): the sampler
%diagnostics pass, and every quantity of the set either passed every
%criterion that applies to it, or is a structural constant the contract
%excludes, or is in the state 'mean_not_certified' (it meets every
%criterion but the tail-k rule). 'reasons' holds failures only, so a row
%in that state adds nothing to it. An empty set cannot pass, and neither
%can a set in which no quantity passed outright.
A.passed = A.evaluable && sampler_ok && isempty(reasons) && any(passed_row) && ...
    all(passed_row(inside) | excluded(inside) | uncertified(inside));
if ~A.passed && isempty(reasons)
    %Nothing failed and nothing was unavailable, and still no row passed
    %outright. Either the set is empty, or it holds rows of which every one
    %is marked or excluded. The two are told apart, because "empty" would
    %mislead for a set that has rows. (Neither can arise from a real gated
    %set, which always holds bounded and signed rows.)
    if any(inside)
        reasons = {'gated_set_incomplete:no_row_passed'};
    else
        reasons = {'gated_set_incomplete:empty'};
    end
end
A.reasons = reasons;
A.codes = local_unique(local_codes(reasons));
if A.passed
    A.status = 'passed';
else
    A.status = 'failed';
    A.failing_strata = s;
    A.failing_labels = {st.label};
end

%REFIT (Spec 3.3): only when every failure is on the allowed list, nothing
%on the never-retried list occurred, and the gate was evaluable. A code on
%neither list does not allow a refit.
A.refit_allowed = ~A.passed && A.evaluable && ~isempty(A.codes) && ...
    all(ismember(A.codes,P.refit.allowed_reasons)) && ...
    ~any(ismember(A.codes,P.refit.never_retried_reasons));

live = inside & ~excluded;
A.worst = local_worst(rows,live,st,s);

%Efficiency notice (Spec 3.2; not a gate).
flag = false(1,K);
ess = nan(1,K);
if K > 0
    flag = live & [rows.efficiency_notice];
    ess = local_num(rows,['ess_' P.efficiency_notice.ess_kind]);
end
A.efficiency_notice = struct('triggered',any(flag), ...
    'ess_kind',P.efficiency_notice.ess_kind, ...
    'fraction_min',P.efficiency_notice.fraction_min, ...
    'ndraws',st.ndraws,'count',nnz(flag),'quantities',{names(flag)}, ...
    'ess',ess(flag),'strata',s(any(flag)));

%THE QUANTITIES WHOSE MEAN IS NOT CERTIFIED (Ruling 1 of 2026-11-20), for
%this analysis and stratum: how many, which, their k (NaN where it could not
%be estimated), and the mark of each ('khat_high' or 'khat_unavailable').
%A display can say "passed; n quantities with mean not certified" from
%passed and count alone.
tail_only = false(1,K);
crossing = false(1,K);
khat = nan(1,K);
marks = cell(1,K);
if K > 0
    tail_only = inside & [rows.tail_only];
    crossing = inside & strcmp({rows.c_khat},'failed');
    khat = local_num(rows,'khat');
    marks = {rows.not_certified};
end
%WHAT count COUNTS: table rows. A participant quantity is one row per
%coefficient kind, so it can add up to three. count_at_kind is the number a
%display of ONE kind needs: the marked rows that do not depend on the kind,
%plus the marked participant rows of that kind (CE, CS, CES). A kind whose
%participant table was not gated in this call is NaN, never zero: zero
%would read as "no participant mean of that kind is marked".
part = false(1,K);
kind = nan(1,K);
if K > 0
    part = strcmp({rows.role},'participant');
    kind = local_num(rows,'reltype');
end
count_at_kind = nan(1,numel(local_kind_tags()));
for c = 1:numel(count_at_kind)
    if ~any(inside & part) || any(inside & part & kind == c)
        count_at_kind(c) = nnz(uncertified & ~part) + nnz(uncertified & part & kind == c);
    end
end
A.mean_not_certified = struct('count',nnz(uncertified), ...
    'quantities',{names(uncertified)},'khat',khat(uncertified), ...
    'reasons',{marks(uncertified)}, ...
    'n_khat_high',nnz(uncertified & strcmp(marks,'khat_high')), ...
    'n_khat_unavailable',nnz(uncertified & strcmp(marks,'khat_unavailable')), ...
    'count_at_kind',count_at_kind,'n_participant_rows',nnz(uncertified & part));

%DESCRIPTIVE ONLY, AND COMPUTED LAST: A.passed, A.refit_allowed, A.reasons
%and A.codes are final above and are not touched here (header,
%whatif_not_a_criterion). Would the verdict differ if the two relative
%standard-error rules were not applied to a quantity whose tail-k rule is
%unmet? The rows concerned would then be in the state 'mean_not_certified',
%so the hypothetical verdict is the pass rule with those rows admitted and
%with no failure reason from any other source.
whatif = false(1,K);
whatif_reasons = cell(1,K);
if K > 0
    whatif = inside & [rows.whatif_mcse_only];
    whatif_reasons = {rows.reason};
end
would_pass = A.evaluable && sampler_ok && isempty(stratum_reasons) && ...
    isempty(st.sampler_codes) && any(passed_row) && ...
    all(passed_row(inside) | excluded(inside) | uncertified(inside) | whatif(inside));
A.whatif_not_a_criterion = struct('question',local_whatif_question(), ...
    'count',nnz(whatif),'quantities',{names(whatif)},'khat',khat(whatif), ...
    'reasons',{whatif_reasons(whatif)},'would_pass',would_pass, ...
    'verdict_would_differ',would_pass ~= A.passed);

%Tail-only record, kept with the fields it had under policy version 3 for
%the readers of that record. Since Ruling 1 of 2026-11-20 its rows are the
%rows of the record above whose k was ESTIMATED, and they no longer fail
%the gate.
applicable = false(1,K);
if K > 0
    %The quantities the tail-k rule applies to: the denominator of any
    %rule stated as a share of crossings.
    applicable = live & ~strcmp({rows.c_khat},'not_applicable');
end
A.tail_only = struct('count',nnz(tail_only),'quantities',{names(tail_only)}, ...
    'khat',khat(tail_only),'n_khat_crossings',nnz(crossing), ...
    'n_khat_applicable',nnz(applicable), ...
    'passes_without_tail_only',A.passed);

A.counts = struct('gated',nnz(inside),'passed',nnz(passed_row), ...
    'failed',nnz(failed),'excluded',nnz(excluded), ...
    'mean_not_certified',nnz(uncertified));
end

function tags = local_kind_tags()
%The three coefficient kinds in the order of their codes 1, 2, 3 (the
%consistency, the stability and the combined universe).
tags = {'CE','CS','CES'};
end

function text = local_whatif_question()
%The question the descriptive record whatif_not_a_criterion answers.
text = ['Would the verdict differ if the two relative standard-error rules ' ...
    '(c_mcse_rel_mean, c_mcse_rel_sd) were not applied to a quantity whose ' ...
    'tail-k rule is unmet? Descriptive only: this record decides nothing.'];
end

function W = local_worst(rows,live,st,s)
%For each criterion, the worst result among the rows it applies to, with
%its quantity and profile (Spec 3.2, "What is retained"). An unavailable
%result is worse than any available one. 'measure' is larger when worse and
%lets the overall record choose among strata.
W = local_empty_worst();
K = numel(rows);
if K > 0
    mcse = local_num(rows,'mcse_mean');
    mu = abs(local_num(rows,'mean'));
    sd = local_num(rows,'sd');
    %Ratios for this report only. The rules themselves are products; here a
    %zero denominator is set to Inf explicitly and nothing is divided by it.
    rel_mean = inf(1,K);
    nz = mu > 0;
    rel_mean(nz) = mcse(nz) ./ mu(nz);
    rel_mean(~isfinite(mcse) | ~isfinite(mu)) = NaN;
    rel_sd = inf(1,K);
    nz = sd > 0;
    rel_sd(nz) = mcse(nz) ./ sd(nz);
    rel_sd(~isfinite(mcse) | ~isfinite(sd)) = NaN;
    elo = local_num(rows,'ess_lower');
    ehi = local_num(rows,'ess_upper');
    lo_applies = live & ~strcmp({rows.c_ess_lower},'not_applicable');
    hi_applies = live & ~strcmp({rows.c_ess_upper},'not_applicable');
    elo(~lo_applies) = Inf;
    ehi(~hi_applies) = Inf;
    %min() skips NaN, and an unavailable endpoint must stay unavailable.
    endpoint = min(elo,ehi);
    endpoint(isnan(elo) | isnan(ehi)) = NaN;

    W.rhat = local_pick(rows,live & ~strcmp({rows.c_rhat},'not_applicable'), ...
        local_num(rows,'rhat'),+1,s);
    W.ess_bulk = local_pick(rows,live & ~strcmp({rows.c_ess_bulk},'not_applicable'), ...
        local_num(rows,'ess_bulk'),-1,s);
    W.ess_tail = local_pick(rows,live & ~strcmp({rows.c_ess_tail},'not_applicable'), ...
        local_num(rows,'ess_tail'),-1,s);
    W.mcse_abs = local_pick(rows,live & ~strcmp({rows.c_mcse_abs},'not_applicable'), ...
        mcse,+1,s);
    W.mcse_rel_mean = local_pick(rows, ...
        live & ~strcmp({rows.c_mcse_rel_mean},'not_applicable'),rel_mean,+1,s);
    W.mcse_rel_sd = local_pick(rows, ...
        live & ~strcmp({rows.c_mcse_rel_sd},'not_applicable'),rel_sd,+1,s);
    W.ess_endpoint = local_pick(rows,lo_applies | hi_applies,endpoint,-1,s);
    W.khat = local_pick(rows,live & ~strcmp({rows.c_khat},'not_applicable'), ...
        local_num(rows,'khat'),+1,s);
end
%Sampler diagnostics: the totals, and the chain with the smallest E-BFMI.
S = st.sampler;
W.divergent = local_worst_entry(S.n_divergent_total,'sampler','all chains',s, ...
    S.c_divergent,S.n_divergent_total);
W.treedepth = local_worst_entry(S.n_max_depth_total,'sampler','all chains',s, ...
    S.c_treedepth,S.n_max_depth_total);
where = 'all chains';
if ~isempty(S.ebfmi) && all(isfinite(S.ebfmi))
    [~,chain] = min(S.ebfmi);
    where = sprintf('chain %d',chain);
end
W.ebfmi = local_worst_entry(S.ebfmi_min,'sampler',where,s,S.c_ebfmi,-S.ebfmi_min);
%The longest run of identical log-density values, and the chain it is in.
where = 'all chains';
longest = NaN;
if ~isempty(S.lp_longest_repeat_run) && all(isfinite(S.lp_longest_repeat_run))
    [longest,chain] = max(S.lp_longest_repeat_run);
    where = sprintf('chain %d',chain);
end
W.frozen = local_worst_entry(longest,'sampler',where,s,S.c_frozen,longest);
end

function e = local_pick(rows,applies,value,direction,s)
%The worst row among those a criterion applies to. direction +1: larger is
%worse; -1: smaller is worse. A NaN value (unavailable) is the worst.
e = local_worst_entry(NaN,'','',s,'not_applicable',-Inf);
idx = find(applies);
if isempty(idx)
    return
end
v = value(idx);
missing = find(~isfinite(v) & ~isinf(v),1);   %NaN, not +/-Inf
if ~isempty(missing)
    k = idx(missing);
    e = local_worst_entry(NaN,rows(k).name,rows(k).profile,s,'unavailable',Inf);
    return
end
[~,j] = max(direction .* v);
k = idx(j);
outcome = 'available';
e = local_worst_entry(v(j),rows(k).name,rows(k).profile,s,outcome,direction * v(j));
end

function e = local_worst_entry(value,quantity,profile,s,outcome,measure)
if ~(isnumeric(measure) && isscalar(measure)) || isnan(measure)
    measure = Inf;   %an unavailable result is the worst
end
e = struct('value',value,'quantity',quantity,'profile',profile, ...
    'stratum',s,'outcome',outcome,'measure',measure);
end

function W = local_empty_worst()
e = local_worst_entry(NaN,'','',NaN,'not_applicable',-Inf);
W = struct('rhat',e,'ess_bulk',e,'ess_tail',e,'mcse_abs',e, ...
    'mcse_rel_mean',e,'mcse_rel_sd',e,'ess_endpoint',e,'khat',e, ...
    'divergent',e,'treedepth',e,'ebfmi',e,'frozen',e);
end

function A = local_overall(A,per,labels)
%The overall gate of one analysis from the gates of its strata. One
%failing stratum fails it, and the failing strata are named.
A.applicable = true;
passed = [per.passed];
A.passed = ~isempty(per) && all(passed);
A.evaluable = ~isempty(per) && all([per.evaluable]);
A.failing_strata = find(~passed);
A.failing_labels = labels(~passed);
reasons = {};
for k = 1:numel(per)
    reasons = [reasons, per(k).reasons]; %#ok<AGROW>
end
A.reasons = local_unique(reasons);
A.codes = local_unique(local_codes(A.reasons));
if A.passed
    A.status = 'passed';
else
    A.status = 'failed';
end
%A refit is allowed only if every stratum that did not pass allows one.
A.refit_allowed = ~A.passed && A.evaluable && ...
    all(passed | [per.refit_allowed]);

%Worst over strata, criterion by criterion.
A.worst = per(1).worst;
fields = fieldnames(A.worst);
for k = 2:numel(per)
    for f = 1:numel(fields)
        if per(k).worst.(fields{f}).measure > A.worst.(fields{f}).measure
            A.worst.(fields{f}) = per(k).worst.(fields{f});
        end
    end
end

notice = [per.efficiency_notice];
A.efficiency_notice = notice(1);
A.efficiency_notice.triggered = any([notice.triggered]);
A.efficiency_notice.count = sum([notice.count]);
A.efficiency_notice.strata = find([notice.triggered]);
A.efficiency_notice.ndraws = [notice.ndraws];
A.efficiency_notice.quantities = {};
A.efficiency_notice.ess = zeros(1,0);
tail = [per.tail_only];
A.tail_only = tail(1);
A.tail_only.count = sum([tail.count]);
A.tail_only.n_khat_crossings = sum([tail.n_khat_crossings]);
A.tail_only.n_khat_applicable = sum([tail.n_khat_applicable]);
A.tail_only.quantities = {};
A.tail_only.khat = zeros(1,0);
for k = 1:numel(per)
    A.efficiency_notice.quantities = [A.efficiency_notice.quantities, ...
        local_prefix(sprintf('stratum %d: ',k),notice(k).quantities)];
    A.efficiency_notice.ess = [A.efficiency_notice.ess, notice(k).ess];
    A.tail_only.quantities = [A.tail_only.quantities, ...
        local_prefix(sprintf('stratum %d: ',k),tail(k).quantities)];
    A.tail_only.khat = [A.tail_only.khat, tail(k).khat];
end
A.tail_only.passes_without_tail_only = ~isempty(per) && ...
    all(passed | [tail.passes_without_tail_only]);
%The quantities whose mean is not certified, over the strata. Each stratum
%keeps its own record; here the counts are summed and every name carries
%its stratum.
mark = [per.mean_not_certified];
A.mean_not_certified = mark(1);
A.mean_not_certified.count = sum([mark.count]);
A.mean_not_certified.n_khat_high = sum([mark.n_khat_high]);
A.mean_not_certified.n_khat_unavailable = sum([mark.n_khat_unavailable]);
A.mean_not_certified.n_participant_rows = sum([mark.n_participant_rows]);
%Per kind, over the strata. A kind that is NaN in any stratum stays NaN.
A.mean_not_certified.count_at_kind = sum(vertcat(mark.count_at_kind),1);
A.mean_not_certified.quantities = {};
A.mean_not_certified.khat = zeros(1,0);
A.mean_not_certified.reasons = {};
%The descriptive what-if record, over the strata: the overall verdict would
%pass only if every stratum's would. It is assembled after A.passed and
%A.refit_allowed above and changes neither.
what = [per.whatif_not_a_criterion];
A.whatif_not_a_criterion = what(1);
A.whatif_not_a_criterion.count = sum([what.count]);
A.whatif_not_a_criterion.quantities = {};
A.whatif_not_a_criterion.khat = zeros(1,0);
A.whatif_not_a_criterion.reasons = {};
A.whatif_not_a_criterion.would_pass = ~isempty(per) && all([what.would_pass]);
A.whatif_not_a_criterion.verdict_would_differ = ...
    A.whatif_not_a_criterion.would_pass ~= A.passed;
for k = 1:numel(per)
    A.mean_not_certified.quantities = [A.mean_not_certified.quantities, ...
        local_prefix(sprintf('stratum %d: ',k),mark(k).quantities)];
    A.mean_not_certified.khat = [A.mean_not_certified.khat, mark(k).khat];
    A.mean_not_certified.reasons = [A.mean_not_certified.reasons, mark(k).reasons];
    A.whatif_not_a_criterion.quantities = [A.whatif_not_a_criterion.quantities, ...
        local_prefix(sprintf('stratum %d: ',k),what(k).quantities)];
    A.whatif_not_a_criterion.khat = [A.whatif_not_a_criterion.khat, what(k).khat];
    A.whatif_not_a_criterion.reasons = [A.whatif_not_a_criterion.reasons, what(k).reasons];
end
counts = [per.counts];
A.counts = struct('gated',sum([counts.gated]),'passed',sum([counts.passed]), ...
    'failed',sum([counts.failed]),'excluded',sum([counts.excluded]), ...
    'mean_not_certified',sum([counts.mean_not_certified]));
end

% =========================================================================
% Records and small utilities
% =========================================================================

function G = local_empty_gate()
A = local_empty_analysis();
%schema 2 since policy version 4: the per-quantity outcome gained the value
%'mean_not_certified' and the table the column not_certified, each analysis
%the record mean_not_certified, and the sampler part the criterion c_frozen
%(header, WHAT CHANGED IN THE RECORD WITH SCHEMA 2).
G = struct('schema',2,'policy_version',NaN,'policy_source','', ...
    'seam_source','psyrat_gamma_difftrt_reported_draws', ...
    'analysis','','nstrata',0,'selection',struct(), ...
    'reason_codes',struct('allowed',{{}},'never_retried',{{}}, ...
    'mean_not_certified',{{}}), ...
    'analysis15',A,'analysis16',A);
G.strata = repmat(local_empty_stratum(),1,0);
G.cost = struct('seam_calls',0,'seam_reltypes',zeros(1,0),'summaries',0, ...
    'table_summary_calls',0,'repeated_seam_calls',0,'repeated_summaries',0, ...
    'seam_records',zeros(1,0),'seam_records_used',zeros(1,0), ...
    'ndraws',zeros(1,0),'rows',zeros(1,0), ...
    'gated_rows',zeros(1,0),'ungated_rows',zeros(1,0), ...
    'participant_rows',zeros(1,0),'precision_calls',zeros(1,0), ...
    'chainorder_blocks',zeros(1,0));
end

function timing = local_empty_timing()
%Wall-clock seconds per stage; NaN for a stage that was not reached.
timing = struct();
timing.seconds = struct('prepare',NaN,'seam',zeros(1,0), ...
    'diagnostics',zeros(1,0),'table',NaN,'finalize',NaN,'total',NaN);
timing.cost = struct();
end

function t = local_clock()
%Wall-clock time in seconds from the system clock, read in UTC so that a
%daylight-saving change cannot fall inside an interval. tic and toc are
%not used: the gate must not depend on, or disturb, a caller's own timer.
t = posixtime(datetime('now','TimeZone','UTC'));
end

function A = local_empty_analysis()
%One gate: not applicable and not passed until shown otherwise.
A = struct('applicable',false,'passed',false,'status','not_applicable', ...
    'evaluable',false,'refit_allowed',false,'reasons',{{}},'codes',{{}}, ...
    'failing_strata',zeros(1,0),'failing_labels',{{}}, ...
    'worst',local_empty_worst());
A.efficiency_notice = struct('triggered',false,'ess_kind','','fraction_min',NaN, ...
    'ndraws',NaN,'count',0,'quantities',{{}},'ess',zeros(1,0),'strata',zeros(1,0));
A.tail_only = struct('count',0,'quantities',{{}},'khat',zeros(1,0), ...
    'n_khat_crossings',0,'n_khat_applicable',0, ...
    'passes_without_tail_only',false);
A.mean_not_certified = struct('count',0,'quantities',{{}},'khat',zeros(1,0), ...
    'reasons',{{}},'n_khat_high',0,'n_khat_unavailable',0, ...
    'count_at_kind',zeros(1,numel(local_kind_tags())),'n_participant_rows',0);
%Descriptive only; see the header. Nothing reads it to decide.
A.whatif_not_a_criterion = struct('question',local_whatif_question(), ...
    'count',0,'quantities',{{}},'khat',zeros(1,0),'reasons',{{}}, ...
    'would_pass',false,'verdict_would_differ',false);
A.counts = struct('gated',0,'passed',0,'failed',0,'excluded',0, ...
    'mean_not_certified',0);
end

function G = local_refuse(G,reason,which)
%A gate that could not be evaluated at all: the named analyses are failed
%with the one reason. which(1) is analysis 15, which(2) analysis 16.
names = {'analysis15','analysis16'};
for k = 1:2
    if which(k)
        A = G.(names{k});
        A.passed = false;
        A.status = 'failed';
        A.evaluable = false;
        A.refit_allowed = false;
        A.reasons = {reason};
        A.codes = local_codes({reason});
        G.(names{k}) = A;
    end
end
end

function s = local_empty_stratum()
s = struct('stratum',NaN,'label','','ndraws',NaN,'niter',NaN,'nchains',NaN, ...
    'reasons',{{}},'reasons16',{{}},'analysis15',local_empty_analysis(), ...
    'analysis16',local_empty_analysis(),'sampler',struct(), ...
    'quantities',local_table(repmat(local_row_template(),1,0)), ...
    'hyperparameters',[],'gated_set',struct(),'contract',struct(), ...
    'resolved',struct(),'lp',struct());
end

function st = local_empty_state()
%Working record of one stratum while the gate runs.
st = struct('label','','reasons',{{}},'reasons16',{{}},'chain_ok',false,'niter',NaN, ...
    'nchains',NaN,'ndraws',NaN,'index',[],'binding',[],'sampler',struct(), ...
    'sampler_codes',{{}},'contract',struct(),'lp',struct(), ...
    'rows',repmat(local_row_template(),1,0),'hyper',[],'resolved',struct(), ...
    'seam_calls_ok',0,'first_call_ok',false,'kdim',NaN,'nblocks',0, ...
    'nrecords',0,'nrecords_used',0);
end

function r = local_row_template()
%One row of the per-quantity table, with every field present and every
%diagnostic unavailable until it has been computed.
r = struct('name','','seam_name','','role','','class','','profile','', ...
    'reltype',NaN,'stan_name','','is_hyperparameter',false, ...
    'in15',false,'in16',false,'gated',false, ...
    'outcome','failed','reason','','reason_list',{{}},'exclusion','', ...
    'mean',NaN,'pt',NaN,'sd',NaN,'rhat',NaN,'ess_bulk',NaN,'ess_tail',NaN, ...
    'ess_mean',NaN,'mcse_mean',NaN,'thr_lower',NaN,'thr_upper',NaN, ...
    'printed_lower',false,'printed_upper',false,'ess_lower',NaN,'ess_upper',NaN, ...
    'khat',NaN,'top1_share',NaN,'longest_repeat_run',NaN, ...
    'c_rhat','unavailable','c_ess_bulk','unavailable','c_ess_tail','unavailable', ...
    'c_mcse_abs','unavailable','c_mcse_rel_mean','unavailable', ...
    'c_mcse_rel_sd','unavailable','c_ess_lower','unavailable', ...
    'c_ess_upper','unavailable','c_khat','unavailable', ...
    'efficiency_notice',false,'tail_only',false,'same_draws_as','','note','', ...
    'kernel_status','not_run','kernel_reasons',{{}},'detail','', ...
    'not_certified','','whatif_mcse_only',false, ...
    'draws_available',false,'signature',nan(1,4));
end

function T = local_table(rows)
%The per-quantity table. Text columns are cell columns, numbers are double
%columns, flags are logical columns; an empty set gives a table with no
%rows and every column.
K = numel(rows);
text = {'name','seam_name','role','class','profile','stan_name','outcome', ...
    'reason','exclusion','c_rhat','c_ess_bulk','c_ess_tail','c_mcse_abs', ...
    'c_mcse_rel_mean','c_mcse_rel_sd','c_ess_lower','c_ess_upper','c_khat', ...
    'same_draws_as','note','kernel_status','detail','not_certified'};
number = {'reltype','mean','pt','sd','rhat','ess_bulk','ess_tail','ess_mean', ...
    'mcse_mean','thr_lower','thr_upper','ess_lower','ess_upper','khat', ...
    'top1_share','longest_repeat_run'};
flag = {'is_hyperparameter','in15','in16','gated','printed_lower', ...
    'printed_upper','efficiency_notice','tail_only'};
order = {'name','seam_name','role','class','profile','reltype','stan_name', ...
    'is_hyperparameter','in15','in16','gated','outcome','reason','exclusion', ...
    'mean','pt','sd','rhat','ess_bulk','ess_tail','ess_mean','mcse_mean', ...
    'thr_lower','thr_upper','printed_lower','printed_upper','ess_lower', ...
    'ess_upper','khat','top1_share','longest_repeat_run','c_rhat','c_ess_bulk', ...
    'c_ess_tail','c_mcse_abs','c_mcse_rel_mean','c_mcse_rel_sd','c_ess_lower', ...
    'c_ess_upper','c_khat','efficiency_notice','tail_only','same_draws_as', ...
    'note','kernel_status','kernel_reasons','detail','not_certified'};
%not_certified is the LAST column on purpose: it was added with schema 2,
%and every column that existed before keeps its position.
T = table();
for f = 1:numel(order)
    name = order{f};
    if any(strcmp(text,name))
        column = cell(K,1);
        for k = 1:K
            column{k} = char(rows(k).(name));
        end
    elseif any(strcmp(number,name))
        column = reshape(local_num(rows,name),K,1);
    elseif any(strcmp(flag,name))
        column = false(K,1);
        for k = 1:K
            column(k) = local_is_true(rows(k).(name));
        end
    else
        %kernel_reasons: the reason codes of psyrat_mcmc_precision, joined.
        column = cell(K,1);
        for k = 1:K
            v = rows(k).(name);
            if iscellstr(v) && ~isempty(v) %#ok<ISCLSTR>
                column{k} = strjoin(reshape(v,1,[]),';');
            else
                column{k} = '';
            end
        end
    end
    T.(name) = column;
end
end

function v = local_num(rows,name)
%Field NAME of every row as a 1-by-K double; NaN where it is not a scalar.
K = numel(rows);
v = nan(1,K);
for k = 1:K
    v(k) = local_scalar(rows(k).(name));
end
end

function v = local_scalar(x)
%A real numeric or logical scalar as a double, NaN otherwise.
v = NaN;
if (isnumeric(x) || islogical(x)) && isscalar(x) && isreal(x)
    v = double(x);
end
end

function c = local_unique(c)
%Distinct entries of a cell array of text, in first-seen order, always as a
%1-by-K row (unique returns a column for some empty inputs, and the lists
%here are concatenated horizontally).
if isempty(c)
    c = cell(1,0);
    return
end
c = reshape(unique(reshape(c,1,[]),'stable'),1,[]);
end

function out = local_prefix(prefix,names)
%PREFIX in front of every name, as a 1-by-K cell row. (strcat is not used:
%it drops the trailing space of a character-vector input.)
out = cell(1,numel(names));
for k = 1:numel(names)
    out{k} = [prefix names{k}];
end
end

function codes = local_codes(reasons)
%The code of each reason: the text before its first colon.
codes = cell(size(reasons));
for k = 1:numel(reasons)
    text = reasons{k};
    colon = find(text == ':',1);
    if isempty(colon)
        codes{k} = text;
    else
        codes{k} = text(1:colon - 1);
    end
end
end

function [selection,seamsel,kinds,why] = local_selection(sel,P)
%SEL over the policy's default selection. seamsel is what is passed to the
%seam (everything but reltype, which is set per call); kinds are the
%coefficient kinds at which the participant table is gated: SEL.reltype, or
%the policy's P.participant_table.reltype.
selection = P.default_selection;
selection.reltype = P.participant_table.reltype;
seamsel = struct();
kinds = [];
why = '';
if isempty(sel)
    sel = struct();
end
if ~isstruct(sel) || ~isscalar(sel)
    why = 'sel_must_be_a_scalar_struct_or_empty';
    return
end
names = fieldnames(sel);
for k = 1:numel(names)
    selection.(names{k}) = sel.(names{k});
end
if isfield(selection,'fault')
    %'fault' is the seam's own test hook. It is not a selection, and it is
    %refused here so that it cannot be reached through the gate.
    why = 'fault_is_not_a_selection';
    return
end
if isfield(selection,'ngrid')
    %A one-node axis has a single node that is both its first and its
    %last, so the surface would have one corner where the gated set needs
    %two per moderator (Spec 3.2: "every corner of the moderator grid").
    g = selection.ngrid;
    if ~(isnumeric(g) && isscalar(g) && isreal(g) && isfinite(g) && ...
            g == round(g) && g >= 2)
        why = 'ngrid_must_be_an_integer_of_at_least_2';
        return
    end
end
kinds = selection.reltype;
ok = isnumeric(kinds) && isreal(kinds) && ~isempty(kinds) && isvector(kinds) && ...
    all(ismember(kinds,[1 2 3])) && numel(unique(kinds)) == numel(kinds);
if ~ok
    why = 'reltype_must_hold_distinct_values_among_1_2_3';
    kinds = [];
    return
end
kinds = reshape(double(kinds),1,[]);
seamsel = rmfield(selection,'reltype');
end

function tf = local_is_gamma_difftrt(REL)
%The condition psyrat_dynrel_summary and the seam use for analyses 15/16.
tf = isstruct(REL) && isscalar(REL) && isfield(REL,'analysis') && ...
    isfield(REL,'family') && ischar(REL.analysis) && ...
    (ischar(REL.family) && strcmp(REL.family,'gamma')) && ...
    isfield(REL,'gammascale') && isequal(REL.gammascale,2) && ...
    any(strcmp(REL.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
end

function tf = local_has_entry(out,field,s)
%True when out.(field) is a cell with an entry for stratum s.
tf = isstruct(out) && isscalar(out) && isfield(out,field) && ...
    iscell(out.(field)) && numel(out.(field)) >= s;
end

function [A,why] = local_stored(out,field,s)
%out.(field){s} as a double array (cell2mat applied to the num2cell form
%the estimation code stores), or [] with a reason.
A = [];
why = '';
if ~local_has_entry(out,field,s)
    why = ['stored_field_absent:' field];
    return
end
v = out.(field){s};
try
    if iscell(v)
        v = cell2mat(v);
    end
catch
    why = ['stored_field_malformed:' field];
    return
end
if ~isnumeric(v) || ~isreal(v) || isempty(v)
    why = ['stored_field_malformed:' field];
    return
end
A = double(v);
end

function label = local_label(labels,s)
%The label of stratum s as text, whatever the type of the label list.
label = sprintf('%d',s);
try
    if iscell(labels)
        label = char(string(labels{s}));
    else
        label = char(string(labels(s)));
    end
catch
    label = sprintf('%d',s);
end
end

function tf = local_is_true(v)
%True only for a real scalar logical or numeric value that is exactly 1.
tf = (islogical(v) || isnumeric(v)) && isscalar(v) && isreal(v) && v == 1;
end

function b = local_block_bytes()
%Largest chain-ordered block the gate builds at once, in bytes (64 MB). A
%memory bound and not a criterion.
b = 2^26;
end

function id = local_id(err)
id = err.identifier;
if isempty(id)
    id = 'unidentified';
end
end
