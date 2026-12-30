function P = psyrat_gamma_difftrt_policy()
%PSYRAT_GAMMA_DIFFTRT_POLICY Numbers and lists of the Gamma 15/16 qualification policy.
%   P = PSYRAT_GAMMA_DIFFTRT_POLICY() returns, as plain data, every number
%   and every list that the convergence and precision gate of the Gamma
%   two-facet dynamic difference analyses 15/16 uses, with the shipped
%   sampler setting, the refit rules, and the fixed lists of the sensitivity
%   rows. The function takes no input, reads nothing, keeps no state and
%   contains no logic: it assigns constants and returns them.
%
%   WHY IT IS A SEPARATE FILE. The file is part of the hashed inference
%   closure of analyses 15/16 (specification, section 3.5, row "Prior and
%   default policy"). A change to any number below is a change to the rule
%   that qualifies a result, and it must be visible as a change to this file
%   and to nothing else. psyrat_gamma_difftrt_gate reads every threshold it
%   applies from the struct returned here and holds none of its own
%   (tests/TestGammaDifftrtGate.m checks both that property and the values).
%
%   R4_SPEC_CONSOLIDATED_rev20261127.md governs this qualification. Ruling 8
%   of 2026-11-27 retains the mean MCSE threshold for bounded coefficients.
%   The identity of policy version 4 records its original sources. Line
%   citations beside its assignments refer to R4_SPEC_CONSOLIDATED.md of
%   2026-11-19, with the rulings in RULINGS_20261119.md and RULINGS_20261120.md
%   and section 2 of ADOPTED_INSTRUCTION_20261118.md. "Spec 3.2" is section 3.2 of the specification, "The gate"; "Spec
%   3.3" is section 3.3, "Sampler setting and refit policy"; "Spec 6" is the
%   passage "P5 in detail" of section 6; "Instr. 2" is item 2 of the
%   instruction's section "Decisions to adopt"; "Ruling 1" and "Ruling 2"
%   are the first two owner rulings of 2026-11-19. The rulings of 2026-11-20
%   are always cited with their date ("Ruling 1 of 2026-11-20"), because
%   their numbers repeat those of the day before.
%
%   WHAT VERSION 4 CHANGED (the rulings of 2026-11-20, which amend the
%   specification text of 2026-11-19 until that text is revised).
%     - Ruling 1 of 2026-11-20. A tail-k crossing disqualifies the QUANTITY
%       only: its mean is marked "not certified", and the fit's gate does
%       not fail for it. The same holds for a k that cannot be estimated.
%       The two reason codes of the tail-k rule therefore left the refit
%       lists and form a list of their own (gate.mean_not_certified_reasons).
%       This settles the pass rule that version 3 marked as provisional
%       (Spec 3.2, "Pass rule, provisional"; section 16, item 1).
%     - Ruling 2 of 2026-11-20. A frozen stretch of a chain, a run of 10 or
%       more consecutive identical log-density values, fails the sampler
%       part and is never retried by adding iterations
%       (gate.lp_frozen_run_min; reason code 'frozen_chain'). This settles
%       section 16, item 5.
%     - Ruling 3 of 2026-11-20 confirms the reading on the participant
%       table (participant_table.reltype); its value did not change.
%
%   WHAT IS PROVISIONAL. Two entries rest on a reading or on a rule the
%   specification marks as not final. They are implemented as written today
%   and are marked PROVISIONAL at the assignment:
%     - which effective sample size the efficiency notice uses (Spec 3.2,
%       "Efficiency notice"; section 14, item 5: "fixed at the freeze");
%     - the default selection used in validation (Spec 3.2, lines 368-372,
%       "a reading (section 12)").
%
%   HOW THE COMPARISONS ARE WRITTEN is the gate's business, but the meaning
%   of each number depends on it, so it is stated with the number: "below"
%   is a strict inequality, "at least" and "at most" include the bound.
%
%   Output: scalar struct P
%     P.version                  integer; raised by one with any change to a
%                                value or a list in this file
%     P.date                     date of that version (text)
%     P.specification            the document the values are taken from
%     P.gate                     thresholds of Spec 3.2
%     P.sampler                  shipped sampler setting, Spec 3.3
%     P.refit                    refit rules and the two lists of reason
%                                codes, Spec 3.3 (the third list of reason
%                                codes, those that mark a quantity without
%                                failing the gate, is
%                                P.gate.mean_not_certified_reasons)
%     P.efficiency_notice        the notice threshold, Spec 3.2
%     P.sensitivity              the six alternative occasion-SD priors, the
%                                fifteen sensitivity quantities, and the
%                                availability rules of the sensitivity rows
%                                and cells, Spec 6 and Ruling 2
%     P.default_selection        the selection used in validation, Spec 3.2
%     P.participant_table        the coefficient kinds at which the
%                                participant table of analysis 16 is gated
%
%   See also PSYRAT_GAMMA_DIFFTRT_GATE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

P = struct();

% ---------------------------------------------------------------------------
% Identity of this policy
% ---------------------------------------------------------------------------
P.version = 4;
P.date = '2026-11-20';
P.specification = ['R4_SPEC_CONSOLIDATED.md (revision of 2026-11-19), sections 3.2, ' ...
    '3.3 and 6 (P5); RULINGS_20261119.md; RULINGS_20261120.md; ' ...
    'ADOPTED_INSTRUCTION_20261118.md, section 2'];

% ---------------------------------------------------------------------------
% The gate, Part 1: sampler diagnostics (Spec 3.2, "Part 1", lines 382-390)
% ---------------------------------------------------------------------------
gate = struct();
%"No divergent transition after warmup, in any chain." (Spec 3.2, line 384)
%The largest admissible total over all chains; the count must be at most it.
gate.divergent_max = 0;
%"No sampling iteration at the maximum tree depth." (Spec 3.2, line 385)
%The largest admissible number of saturated iterations over all chains.
gate.treedepth_saturated_max = 0;
%"E-BFMI of at least 0.3 in every chain." The ratio is computed within each
%chain; the pooled value CmdStan prints is not the gate's quantity.
%(Spec 3.2, lines 386-388)
gate.ebfmi_min = 0.3;
%A FROZEN STRETCH OF A CHAIN (Ruling 2 of 2026-11-20: "A run of 10 or more
%consecutive identical log-density values in any chain fails the sampler
%criteria."). This number is the SHORTEST run that fails. A run is counted
%as the number of identical consecutive VALUES, not of repeats: ten
%identical values in a row are a run of 10, and a chain in which no value
%repeats has a longest run of 1. The longest run must be BELOW this number
%in every chain, so nine equal values in a row pass and ten fail. A chain
%that repeats one value has stayed at one state: at each of those
%iterations the sampler ended where it began (for NUTS, the point it
%selected from the trajectory was the starting point). The
%per-quantity diagnostics can pass such a chain (in a review simulation one
%chain frozen for its last 20% passed R-hat and every effective-sample-size
%threshold in 47% of fits), which is why it has a criterion of its own.
%WHY 10 AND NOT 2 OR 3 (GATE_DECISIONS_BEFORE_PILOT_20261119.md, item 2;
%statistical review UNIT05B_REVIEW_STATS.md, question 5). The stored lp__
%values are the numbers CmdStan printed, so two different states can print
%the same value. In the audited fits they have EIGHT significant digits
%(audit-existing-fits/RESULTS.md: lp__ near -21,000 and -102,000, printed to
%0.001 and 0.01). The specification (section 16, item 5) and the decision
%note say six; that is an error in those texts. With eight digits the review
%puts the chance of such a coincidence at about 2e-5 for one adjacent pair
%at the reference size (it would be about 2e-3 with six). A run of 10 needs
%nine such pairs in a row, which rounding cannot produce (a probability of
%the order of 1e-40 in a 2,000-draw chain, and 1e-22 with six digits),
%whereas a cutoff of 2 or 3 would depend on the size of the dataset. In the
%20 healthy chains of the audit the longest run was 1 in 19 chains and 2 in
%one.
gate.lp_frozen_run_min = 10;
%"For every quantity of the gated set: rank-normalized split R-hat below
%1.01" (Spec 3.2, line 389). Strict: R-hat must be below this number.
gate.rhat_max = 1.01;
%"bulk effective sample size of at least 400" (Spec 3.2, lines 389-390).
gate.ess_bulk_min = 400;
%"tail effective sample size of at least 400" (Spec 3.2, line 390).
gate.ess_tail_min = 400;

% ---------------------------------------------------------------------------
% The gate, Part 2: precision by class (Spec 3.2, "Part 2", lines 398-432)
% ---------------------------------------------------------------------------
%Bounded coefficients (G, D and printed ICCs): "The Monte Carlo standard
%error of the posterior mean is at most 0.005 in absolute value." No
%relative rule, no tail rule and no endpoint-indicator rule applies to this
%class. (Spec 3.2, lines 400-403; Instr. 2)
gate.bounded = struct();
gate.bounded.mcse_abs_max = 0.005;

%Positive unbounded quantities (Spec 3.2, items 1 to 5, lines 405-420;
%Instr. 2, items 1 to 5).
gate.positive = struct();
%Item 2: the standard error of the mean is "at most 5% of the mean and at
%most 5% of the posterior SD". Both are product comparisons: the standard
%error against this number times the absolute mean, and against this number
%times the SD. (Spec 3.2, lines 410-412)
gate.positive.mcse_rel_mean_max = 0.05;
gate.positive.mcse_rel_sd_max = 0.05;
%Item 3: the effective sample size of the indicator "draw at or below the
%printed endpoint" is "at least 1,000 at each printed interval endpoint, at
%the selected width". (Spec 3.2, lines 413-415)
gate.positive.ess_endpoint_min = 1000;
%Item 4: "The estimated upper-tail k is below 0.5." Strict: k must be below
%this number. An unavailable k never passes. (Spec 3.2, lines 416-419)
%WHAT NOT MEETING THIS RULE DOES is set below, at
%gate.mean_not_certified_reasons (Ruling 1 of 2026-11-20): it marks the
%quantity and does not fail the gate.
gate.positive.khat_max = 0.5;
%The tail the k describes: "Right tail only." (Spec 3.2, "Estimators",
%line 461). Passed to psyrat_mcmc_precision as its 'tail' option.
gate.positive.khat_tail = 'right';

%Signed quantities: "the Monte Carlo standard error of the mean is at most
%5% of the posterior SD; and the quantile-indicator effective sample size is
%at least 1,000 at any printed interval endpoint. No relative-to-mean rule
%and no tail-k rule applies" (Spec 3.2, lines 422-426; Ruling 1).
gate.signed = struct();
gate.signed.mcse_rel_sd_max = 0.05;
gate.signed.ess_endpoint_min = 1000;

%REASON CODES THAT MARK A QUANTITY AND NEVER FAIL THE GATE (Ruling 1 of
%2026-11-20: "A tail-k crossing disqualifies the quantity only. A gated
%quantity whose estimated right-tail k is 0.5 or more (or whose k cannot be
%estimated, under the existing unavailable-diagnostic rule) is displayed
%with its mean marked as not certified. It does not fail the fit's gate, and
%it does not by itself trigger a refit. Every other criterion is unchanged.
%The record keeps every crossing"). As the reason codes
%psyrat_gamma_difftrt_gate emits for its tail-k criterion:
%  'khat_high'         an ESTIMATED k at or above gate.positive.khat_max
%  'khat_unavailable'  a k that could not be estimated (ties in the tail, a
%                      degenerate tail fit, too few tail draws)
%A quantity that meets every other criterion that applies to it and carries
%one of these codes is in the state 'mean_not_certified': neither passed nor
%failed. A quantity that also fails another criterion is failed, for that
%other criterion. The codes are on NEITHER refit list below, because they
%are not failures of the gate; a refit is decided by the failures alone.
%WHY THE BOUNDED COEFFICIENTS ARE UNTOUCHED BY A CROSSING. The tail-k rule
%applies only to positive unbounded quantities (variance components, SDs,
%standard errors of measurement). The generalizability and dependability
%coefficients and the ICCs are bounded, are gated by the absolute standard
%error above, and are never under the tail-k rule, so a heavy tail in one
%variance row does not make the mean of a bounded coefficient imprecise.
gate.mean_not_certified_reasons = {'khat_high', 'khat_unavailable'};
P.gate = gate;

% ---------------------------------------------------------------------------
% Efficiency notice (Spec 3.2, "Efficiency notice", lines 495-497)
% ---------------------------------------------------------------------------
%"A result carries an efficiency notice when the effective sample size of a
%reported quantity is below 10% of the retained draws. The notice is not a
%gate."
P.efficiency_notice = struct();
P.efficiency_notice.fraction_min = 0.10;
%PROVISIONAL. "Which effective sample size it uses is fixed at the freeze
%(section 14)." The bulk effective sample size is the reviewer's
%recommendation recorded in section 15, row 14, which is "not in force". It
%is used here so that the notice can be computed at all; the gate's table
%keeps the bulk, tail and mean effective sample sizes of every quantity, so
%the notice can be recomputed under another choice. Allowed values: 'bulk',
%'tail', 'mean'.
P.efficiency_notice.ess_kind = 'bulk';

% ---------------------------------------------------------------------------
% Shipped sampler setting, analyses 15 and 16 only (Spec 3.3, lines 504-506)
% ---------------------------------------------------------------------------
%"Four chains; 1,000 warmup and 2,000 sampling iterations; adaptation target
%0.95; maximum tree depth 12; initialization radius 0.1."
P.sampler = struct();
P.sampler.nchains = 4;
P.sampler.num_warmup = 1000;
P.sampler.num_samples = 2000;
P.sampler.adapt_delta = 0.95;
P.sampler.max_treedepth = 12;
P.sampler.init_radius = 0.1;
%"The shipped default is no within-chain parallelization (withinchain = 1 ...).
%Every scored fit is non-threaded." (Spec 3.3, "Threads", lines 538-542)
P.sampler.withinchain = 1;

% ---------------------------------------------------------------------------
% Refit rules (Spec 3.3, "Refit", lines 508-522)
% ---------------------------------------------------------------------------
P.refit = struct();
%"it is repeated with both iteration counts doubled and the same seed, at
%most twice" (Spec 3.3, lines 508-510); "After two doublings no further
%refit is made." (line 522)
P.refit.max_doublings = 2;
%The factor applied to both iteration counts at each refit (line 509).
P.refit.iteration_factor = 2;
%"(1,000 + 2,000, then 2,000 + 4,000, then 4,000 + 8,000)" (line 510). Rows
%are the first fit and the two refits; columns are warmup and sampling.
P.refit.iteration_ladder = [1000 2000; 2000 4000; 4000 8000];
%"the same seed" (line 509); "The same seed is used for every fit of a run."
%(Spec 3.3, "Seeds", line 531)
P.refit.same_seed = true;

%ALLOWED REASONS, as the reason codes psyrat_gamma_difftrt_gate emits. A fit
%may be refitted only if every one of its failure codes is in this list.
%(Spec 3.3, lines 512-515)
%NOT IN THIS LIST SINCE VERSION 4: 'khat_high'. Spec 3.3 (lines 513-515)
%lists "an estimated tail k at or above 0.5" among the allowed reasons.
%Under Ruling 1 of 2026-11-20 a crossing no longer fails the gate, so it
%"does not by itself trigger a refit", and it is not a failure code at all
%(gate.mean_not_certified_reasons above).
P.refit.allowed_reasons = { ...
    'rhat_high', ...            %"an R-hat at or above 1.01"
    'ess_bulk_low', ...         %"an effective sample size below its threshold"
    'ess_tail_low', ...         %   (bulk, tail, and the endpoint indicator)
    'ess_endpoint_low', ...
    'mcse_abs_high', ...        %"a Monte Carlo standard error above its
    'mcse_rel_mean_high', ...   %   tolerance" (bounded; 5% of the mean;
    'mcse_rel_sd_high'};        %   5% of the SD)

%NEVER RETRIED by increasing iterations, as the gate's reason codes. Three
%groups, each with its source.
%NOT IN THIS LIST SINCE VERSION 4: 'khat_unavailable' (Ruling 1 of
%2026-11-20; see gate.mean_not_certified_reasons).
P.refit.never_retried_reasons = { ...
    ... %(a) "a divergent transition; a saturated tree depth; an E-BFMI below
    ... %    0.3" (Spec 3.3, lines 516-517; D7 s.5; Instr. 5), and a frozen
    ... %    stretch of a chain, which Ruling 2 of 2026-11-20 classes with
    ... %    them ("no refit by adding iterations"): a chain that stays at
    ... %    one state is a failure of the sampler, not a shortage of draws
    'divergent_transitions', 'treedepth_saturated', 'ebfmi_low', 'frozen_chain', ...
    ... %(b) "an unavailable or nonfinite precision diagnostic. It ends the
    ... %    run as unqualified with its reason (Adj., A-6). The same holds
    ... %    for unavailable sampler diagnostics and for an unavailable R-hat
    ... %    or effective sample size" (Spec 3.3, lines 518-521; the second
    ... %    sentence is a reading recorded in section 12)
    'sampler_diag_unavailable', 'rhat_unavailable', 'ess_bulk_unavailable', ...
    'ess_tail_unavailable', 'ess_endpoint_unavailable', 'mcse_unavailable', ...
    'precision_unavailable', 'nonfinite_draws', ...
    'draws_unavailable', 'constant_chain', ...
    ... %    structural constants (Spec 3.2, lines 434-443): a constant the
    ... %    contract does not name "is not excluded: its diagnostics are
    ... %    unavailable, and it fails"; a constant the contract names is
    ... %    checked against its contract value
    'constant_not_in_contract', 'structural_constant_value_mismatch', ...
    'structural_constant_value_unavailable', ...
    ... %(c) the gate could not be evaluated: "A missing sampler diagnostic,
    ... %    a missing chain or draw index, a seam value that does not
    ... %    reproduce the printed number ... makes the result unqualified
    ... %    with the reason recorded. Nothing unavailable counts as a pass."
    ... %    (Spec 3.2, lines 445-448). None of these is a failure "only
    ... %    through" an allowed criterion (Spec 3.3, line 508).
    'chain_order_unavailable', 'legacy_no_capture', 'seam_not_ok', ...
    'gated_set_incomplete', 'hyperparameter_row_mismatch', 'class_unknown', ...
    'building_block_error', 'malformed_result', 'bad_selection', ...
    'not_gamma_difftrt', 'policy_override', 'seam_override'};

% ---------------------------------------------------------------------------
% Sensitivity rows (Spec 6, "P5 in detail", lines 1285-1296; Instr. 3)
% ---------------------------------------------------------------------------
P.sensitivity = struct();
%"six alternative occasion-prior rows (half-t(3) cores of scale 0.50, 0.35,
%and 0.10; half-normal cores of scale 0.25, 0.10, and 0.05)" (lines
%1286-1287). df is the degrees of freedom of the half-t core and NaN for a
%half-normal core. The order is the order of the specification.
P.sensitivity.alternative_priors = struct( ...
    'family', {'half_t', 'half_t', 'half_t', 'half_normal', 'half_normal', 'half_normal'}, ...
    'df',     {3,        3,        3,        NaN,           NaN,           NaN}, ...
    'scale',  {0.50,     0.35,     0.10,     0.25,          0.10,          0.05});

%"Each row has 15 cells, at the reference profile and the default projection:
% - the six coefficients, G and D for the consistency, stability, and
%   combined universes;
% - the three occasion components (event 1, event 2, and the difference);
% - the relative SEM paired with each G and the absolute SEM paired with
%   each D (six)." (lines 1288-1293)
%Each entry has a stable name, the class whose tolerance applies to it
%(Spec 3.2), the coefficient type where it has one, and the name of the same
%quantity among the gated quantities ('' where the per-draw seam does not
%return it: the group surface stores no SEM). The coefficient types are
%written as the toolbox tags them: CE is the consistency (equivalence)
%universe, reltype 1; CS the stability universe, reltype 2; CES the combined
%universe, reltype 3. G is the generalizability coefficient (relative error)
%and D the dependability coefficient (absolute error).
P.sensitivity.profile = 'reference';     %every moderator at zero (line 1288)
P.sensitivity.projection = 'default';    %the default projection (line 1288)
P.sensitivity.quantities = struct( ...
    'name', {'G.CE', 'D.CE', 'G.CS', 'D.CS', 'G.CES', 'D.CES', ...
             'occasion.event1', 'occasion.event2', 'occasion.difference', ...
             'SEMg.CE', 'SEMd.CE', 'SEMg.CS', 'SEMd.CS', 'SEMg.CES', 'SEMd.CES'}, ...
    'class', {'bounded', 'bounded', 'bounded', 'bounded', 'bounded', 'bounded', ...
              'positive', 'positive', 'positive', ...
              'positive', 'positive', 'positive', 'positive', 'positive', 'positive'}, ...
    'reltype', {1, 1, 2, 2, 3, 3, NaN, NaN, NaN, 1, 1, 2, 2, 3, 3}, ...
    'gated_name', {'surface.CE.reference.G', 'surface.CE.reference.D', ...
                   'surface.CS.reference.G', 'surface.CS.reference.D', ...
                   'surface.CES.reference.G', 'surface.CES.reference.D', ...
                   'varcomp.sigma^2_o,1(0)', 'varcomp.sigma^2_o,2(0)', ...
                   'varcomp.sigma^2_o_delta(0)', ...
                   '', '', '', '', '', ''});

%AVAILABILITY OF THE SENSITIVITY ROWS AND CELLS (Spec 6, "Product-side
%availability", lines 1298-1310; Ruling 2). Read by
%psyrat_gamma_difftrt_sensitivity and psyrat_gamma_difftrt_sensitivity_table,
%which hold no threshold of their own.
%"A row is unavailable if its Kish effective size is below 10% of the
% retained draws or its weight k is 0.7 or more." (lines 1300-1301) A row
%passes when its Kish effective sample size is AT LEAST this fraction of the
%draws and the estimated k of its weights is BELOW the maximum.
P.sensitivity.kish_fraction_min = 0.10;
P.sensitivity.weight_khat_max = 0.7;
%"A cell of an available row is unavailable if the ratio-estimator standard
% error of its mean fails the tolerance of its class in section 3.2, if its
% weighted endpoint effective sample size is below 1,000, or if the k of the
% absolute centered influence values of its mean is 0.5 or more or
% unavailable." (lines 1302-1305) A cell passes when the effective sample
%size at each endpoint is AT LEAST the minimum and that k is BELOW the
%maximum. The tolerance of the standard error is the class tolerance of
%P.gate (bounded, positive) and is not repeated here.
%THE SPECIFICATION GIVES THE SAME TWO NUMBERS IN BOTH PLACES: 1,000 for the
%endpoint effective sample size and 0.5 for the tail k of the positive class
%(Spec 3.2, items 3 and 4, set above as P.gate.positive.ess_endpoint_min and
%P.gate.positive.khat_max) and for a sensitivity cell (Spec 6, quoted here).
%They are therefore ASSIGNED FROM the gate values, not typed a second time,
%so that the two cannot drift apart. If the owner ever gives the sensitivity
%cells a number of their own, replace the assignment by that number and raise
%P.version.
%RULING 1 OF 2026-11-20 DOES NOT REACH THE SENSITIVITY CELLS. It changes
%what a crossing does to a gated quantity of the fit. A sensitivity cell
%whose influence k is at or above this number, or unavailable, is still
%unavailable (Spec 6, quoted above); gate.mean_not_certified_reasons is not
%read by the sensitivity functions.
P.sensitivity.ess_endpoint_min = P.gate.positive.ess_endpoint_min;
P.sensitivity.influence_khat_max = P.gate.positive.khat_max;
%Ruling 2 (RULINGS_20261119.md): the validation gates a cell only where that
%k is BELOW 0.25 on the reweighted and on the refit side, while the product
%prints cells up to influence_khat_max. This number classifies cells for the
%validation. It hides none.
P.sensitivity.validation_influence_khat_max = 0.25;
%PROVISIONAL: A CANDIDATE, NOT A RULING. "The implementation design proposes
% an outermost-shell mass of at most 1e-6 and a change of at most 1e-3 in any
% log weight at half resolution; those two numbers are a candidate from a
% design input and not a ruling." (lines 1319-1322) A draw passes the
%quadrature check when both quantities are AT MOST these values; they are
%passed to psyrat_gamma_difftrt_occ_marginal as tol_shell and tol_logm.
P.sensitivity.quadrature_shell_max = 1e-6;
P.sensitivity.quadrature_logweight_change_max = 1e-3;

% ---------------------------------------------------------------------------
% Default selection used in validation (Spec 3.2, lines 368-372)
% ---------------------------------------------------------------------------
%PROVISIONAL (a reading; section 12). "In validation the gate is evaluated
%at the default selection: 95% intervals, the default projection
%(production's trial-count rule and one occasion; D7 s.5), and all three
%coefficient kinds."
%  CI      the interval width.
%  obs     [] selects production's trial-count rule (each event's median
%          number of trials per occupied cell; Spec 1.4).
%  nocc    [] selects one occasion (psyrat_dynrel_summary resolves an empty
%          value to 1 for analyses 15/16).
P.default_selection = struct();
P.default_selection.CI = 0.95;
P.default_selection.obs = [];
P.default_selection.nocc = [];

% ---------------------------------------------------------------------------
% Coefficient kinds of the gated participant table (analysis 16)
% ---------------------------------------------------------------------------
%RULED (Ruling 3 of 2026-11-20: "The participant table of analysis 16 is
%gated at all three coefficient kinds, at fit time and in validation (the
%gate as implemented)."). THIS ONE LINE HOLDS THE RULE.
%The group surface is gated for all three coefficient kinds whatever this
%value is. The participant table of analysis 16 holds one kind at a time
%(the kind the user selects), and Spec 3.2 does not say whether "all three
%coefficient kinds" of the default selection (lines 368-370) covers it. The
%ruling is that it does: the default gate evaluates the participant
%table at each kind listed here (1 CE, the consistency universe; 2 CS, the
%stability universe; 3 CES, the combined universe). The cost is one call of
%the per-draw seam, and one participant table of 6 rows per participant,
%for each kind listed. A caller's SEL.reltype replaces it for one call.
P.participant_table = struct();
P.participant_table.reltype = [1 2 3];
end
