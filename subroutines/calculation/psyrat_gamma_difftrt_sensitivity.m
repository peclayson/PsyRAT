function [rec,timing] = psyrat_gamma_difftrt_sensitivity(REL,s,policy_for_test,engine_for_test)
%PSYRAT_GAMMA_DIFFTRT_SENSITIVITY Fit-time record for the prior-sensitivity rows, Gamma 15/16.
%
%  [rec,timing] = psyrat_gamma_difftrt_sensitivity(REL,s)
%
%WHAT THIS IS FOR. With two fitted occasion levels the occasion variance of
%analyses 15/16 is dominated by its prior, so every two-occasion result shows,
%beside the fitted-prior row, the main quantities recomputed under six
%alternative priors for the two occasion SDs (specification, "P5 in detail",
%"What the product prints"; adopted instruction, section 3). Nothing is
%refitted. For each posterior draw this function computes
%  (1) the importance weight of the draw under each alternative, with the two
%      occasion SDs and their correlation integrated out, and
%  (2) a redraw of those three parameters from their conditional distribution
%      under each alternative,
%both with psyrat_gamma_difftrt_occ_marginal, whose header derives why a
%reported quantity that depends on the occasion SDs must be recomputed from
%the redraw and may not be obtained by reweighting the stored values
%(instruction, section 3, last paragraph of "Sensitivity rows"; specification,
%"Validity of the reweighting engine", first bullet).
%
%It returns a RECORD per stratum. The record holds what does not depend on
%what a user selects in the viewer. psyrat_gamma_difftrt_sensitivity_table
%turns a record into the printed rows for one selection.
%
%INPUTS
%  REL   a fitted result of analysis 15 (ic_diff_dynrel_trt) or 16
%        (ic_diff_dynrel_sserrvar_trt), Gamma family on the SD scale. Read
%        only: nothing in it is changed.
%  s     the strata: a scalar index, a vector of indices, or 'all' (default).
%  policy_for_test  TEST SEAM. A struct in the layout of
%        psyrat_gamma_difftrt_policy that replaces the policy for this call.
%        A record made with it carries policy_override = true, and the table
%        function then never reports a completed analysis.
%  engine_for_test  TEST SEAM. A struct with either or both of
%          .opts         options passed to psyrat_gamma_difftrt_occ_marginal
%                        (so that a test can break the quadrature);
%          .logw_factor  N-by-6 array added to the engine's log weights
%                        before any statistic is formed (so that a test can
%                        plant weights with a known tail).
%        A record made with it carries engine_override = true, with the same
%        consequence.
%
%OUTPUTS
%  rec     1-by-K struct array, one element per requested stratum, with the
%          same fields whatever happened (listed at local_empty_record).
%  timing  1-by-K struct array with the seconds spent (total and in the
%          engine). Kept OUT of the record so that the record is a pure
%          function of REL and the policy (see REPRODUCIBILITY).
%
%NEVER THROWS for any REL: a legacy, foreign or damaged result gives a record
%whose status says so. An option that is malformed is a programming error and
%is reported the same way (status 'unavailable'), because this function runs
%at the end of a fit and must not destroy it.
%
%--------------------------------------------------------------------------
%STATUS OF A RECORD
%--------------------------------------------------------------------------
%  'computed'        weights and redraws exist. Whether each ROW may be shown
%                    is a separate matter: see rows(j).available.
%  'not_applicable'  the rows do not exist for this stratum: the result is
%                    not a Gamma 15/16 result, or the number of fitted
%                    occasion levels is not two. Under the adopted texts the
%                    rows are defined "for every two-occasion result"
%                    (instruction, section 3; specification, "P5 in detail");
%                    three or more occasions are not applicable, whatever the
%                    engine could compute.
%  'unavailable'     the rows should exist and cannot be computed. reasons
%                    says why, as 'code' or 'code:detail':
%      occasion_count_unavailable    no source gives the fitted count
%      occasion_count_inconsistent   the sources disagree (see below)
%      occasion_effects_unavailable  REL.out.r_occ{s} is missing or malformed
%                                    (a result fitted before unit 3 captured
%                                    it; detail is the capture's own reason)
%      chain_order_unavailable       the draw index of the stratum is absent,
%                                    not verified, or bound to other draws
%                                    (detail: reason of
%                                    psyrat_gamma_difftrt_chainorder)
%      prior_fields_unavailable      the stored priors.gamma lacks the
%                                    occasion-prior fields or holds an
%                                    invalid value
%      seed_unavailable              REL.seed is missing or not a seed
%      stored_draws_inconsistent     sd_occ, cor_o or r_occ do not have one
%                                    row per indexed draw
%      policy_incomplete             the policy lacks a number or a list this
%                                    function needs (detail: the field)
%      building_block_error          a function this one calls raised an
%                                    error (detail: block and identifier)
%      bad_stratum_index, malformed_result, bad_test_seam
%
%THE FITTED OCCASION COUNT is read from every source the result offers: the
%second dimension of REL.out.r_occ{s} (the rows that enter the sufficient
%statistic), NOCC of the Stan data (REL.out.gamma_difftrt_design{s}), and
%REL.out.nocc(s) (the count the few-occasion notice uses). Sources that are
%present must agree; a disagreement is 'occasion_count_inconsistent', never a
%guess, because the count is the exponent of the likelihood of the occasion
%effects and a wrong one would give wrong weights without any other symptom.
%
%--------------------------------------------------------------------------
%WHAT IS STORED, WHAT IS RECOMPUTED AT VIEW TIME, AND WHY
%--------------------------------------------------------------------------
%The printed rows depend on the viewer's selection: the interval width, the
%D-study projection (trials per event and occasions), and the surface target.
%The weights and the redraws do NOT: they are functions of the stored
%occasion effects, the priors and the uniforms alone. So:
%  STORED here, once per fit:
%    logw    N-by-6   log importance weights, alternative j against the
%                     fitted prior, in the stored draw order
%    theta   N-by-3-by-6  redraws [s1 s2 rho] under each alternative, in the
%                     stored draw order
%    theta_fitted_redraw  N-by-3  the same redraw under the FITTED prior. It
%                     enters no row. It is kept because, if the stored
%                     occasion effects are what the engine's derivation says
%                     they are, it has the distribution of the stored
%                     sd_occ and cor_o draws; a later unit can compare the
%                     two on a real fit.
%    the quadrature record, the row screens (Kish effective sample size and
%    weight k), the fitted prior, the seed derivation, the bindings, and a
%    content digest of the redraws, log weights, row screens and identity
%    flags (local_content_digest), which the table function checks.
%  RECOMPUTED by the table function, for the selection at hand:
%    the per-draw values of the fifteen quantities under each alternative,
%    THROUGH the production per-draw seam with the stored occasion SDs and
%    correlation replaced by the redraw; their weighted means and interval
%    endpoints; and the precision diagnostics of every cell.
%The design note of 2026-11-19 proposed to store the redrawn quantity draws
%(N-by-15-by-6). That would fix the projection and the surface target at
%their defaults, and the table would then be wrong for any other selection.
%Storing theta costs less and is correct for every selection. No refit is
%ever needed, and no selection needs this function to run again.
%
%SIZE. Per stratum the record holds 6 + 18 + 3 = 27 doubles per draw, 6
%logicals and one uint8: about 1.8 MB at 8,000 draws and 7 MB at 32,000.
%TIME. The engine dominates. In its own test class (MATLAB R2025b, one
%session) 8,000 draws of two occasions under seven priors, with the redraw,
%took 7.9 s; the cost is linear in the number of draws, so about 32 s at
%32,000. Everything else here (chain ordering, the weight k of six rows,
%fingerprints) is small beside it. This function itself was not timed.
%
%--------------------------------------------------------------------------
%THE PRIORS
%--------------------------------------------------------------------------
%FITTED. Read from the result: REL.priors.gamma, through
%psyrat_gamma_difftrt_occ_prior_set, which validates the family and scale of
%the core with the model builder's own validator, and the tail scale and the
%LKJ shape. Nothing is assumed: a fit stored under half-t(3, 0.35) has that
%prior in the denominator of every weight (instruction, section 3: "Use the
%actual stored fitted prior, not an assumed default").
%ALTERNATIVES. The six cores of psyrat_gamma_difftrt_policy
%(P.sensitivity.alternative_priors), in the policy's order. The tail scale
%and the LKJ shape stay at the fitted values ("Keep the quartic factor and
%the other priors fixed"). The policy writes a family as 'half_t' with df 3
%or 'half_normal'; the engine's names are 'halft3' and 'halfnormal'. Any
%other family, or a half-t with another df, is 'policy_incomplete'.
%An alternative that EQUALS the fitted prior is kept as a row (no row is ever
%dropped) and marked identical_to_fitted. Its weights are exactly one.
%
%--------------------------------------------------------------------------
%THE UNIFORMS, AND REPRODUCIBILITY
%--------------------------------------------------------------------------
%The redraw needs three uniform numbers per draw. They come from a LOCAL
%stream; the global stream is neither read nor advanced.
%  stream seed = mod(REL.seed + 1000003*s + 15485863*a, 2^32)
%with s the stratum number and a = 15 or 16, the analysis. The two odd
%multipliers only serve to give every stratum and each of the two analyses a
%different stream from the same stored seed (the engine's header: one matrix
%of uniforms must not serve two strata or two analyses). The generator is
%RandStream('mt19937ar','Seed',seed), and
%  Uc = rand(stream,N,3)
%is read as one row per draw IN CHAIN ORDER: row (c-1)*niter + t belongs to
%iteration t of chain c. The stored draws are in MatlabStan's permuted order,
%stored(k,:) = chain_ordered(perm(k),:) (psyrat_gamma_difftrt_chainorder), so
%the uniforms handed to the engine are Uc(perm,:). The uniforms of a draw are
%thereby tied to its chain and iteration, not to where the permutation put
%it. They are independent of the draws: the sampler ran in CmdStan with its
%own generator, and the permutation, which MatlabStan draws from MATLAB's
%generator seeded with the stored seed itself, only moves rows.
%A rerun on the same result with the same policy reproduces the record bit
%for bit: every input is stored, the stream is seeded as above, and no time,
%path or machine name enters the record. tests/TestGammaDifftrtSensitivity.m
%checks it with isequaln.
%
%--------------------------------------------------------------------------
%THE ROW SCREENS (specification, "Product-side availability", "Row")
%--------------------------------------------------------------------------
%Row j is available only if all three hold. Each rule is written in the
%positive form, the form that is true only for an acceptable value, so an
%unavailable number can never pass (the convention of the gate).
%  quadrature   every draw was computed by the engine (reason 0) and passed
%               both self-checks for the fitted prior and for alternative j
%               (shell mass at most the policy tolerance; change of the log
%               weight at half resolution at most the policy tolerance).
%               READING: one failing draw fails the row. The texts say "a
%               row whose quadrature check fails is unavailable" and do not
%               speak of a share of draws; the counts are recorded so that
%               another rule can be evaluated.
%  Kish         (sum w)^2 / sum(w^2) at least the policy fraction of the
%               draws. "below 10% of the retained draws" is unavailable.
%  weight k     the generalized-Pareto shape of the right tail of the
%               weights, psyrat_pareto_khat on the weights in chain order at
%               its default tail length, below the policy maximum. "0.7 or
%               more" is unavailable; an unavailable estimate is unavailable
%               too. ONE EXCEPTION, the identity row: an alternative that IS
%               the fitted prior has weights of exactly one (written by
%               construction, below); there is no tail to fit and overlap is
%               perfect, so it passes, with weight_khat NaN and
%               weights_constant true. Equal weights for any OTHER
%               alternative are a failure with the reason
%               weights_constant_not_identical: two different priors cannot
%               give equal weights on every draw, so equal log weights there
%               mean a broken engine or a mixed-up prior list, and such a
%               row with unit weights and a redraw would be the unweighted
%               shortcut.
%These screens are necessary, not sufficient (instruction, section 3). The
%cell rules are the table function's.
%
%AN ALTERNATIVE THAT IS THE FITTED PRIOR (identical_to_fitted: same family,
%scale, tail scale and LKJ shape). Its log weights are WRITTEN as exact zeros
%and the table gives it the stored draws; neither rests on two columns of the
%quadrature being equal bit for bit. The engine's own column for it is kept
%as a check of the engine: quad.identical_logw_max_abs(j) is the largest
%absolute log weight the engine returned over the draws it computed (0 when
%its two columns agree exactly), and a value above the policy's tolerance for
%a log weight, or an unavailable one, makes the row unavailable with the
%reason identical_prior_engine_mismatch.
%
%WHAT TO EXPECT. From simulation, not from real results: the unit 8b
%statistical review (reviews/UNIT08B_REVIEW_STATS.md of the release folder,
%finding M1) drew 40 sets of 8,000 independent S from the prior predictive
%under the shipped half-normal(0.15) prior at two occasions, the limit in
%which the data say nothing about the occasion SDs, and computed the weight k
%with a port of psyrat_pareto_khat at a relative efficiency of one. Median
%[interquartile range], and the share of the 40 sets on the wrong side of
%each rule:
%                      Kish, % of draws     weight k             k >= 0.7  Kish < 10%
%   half-t 0.50         3.1 [ 1.2,  5.8]    0.75 [ 0.64,  0.80]    70%       95%
%   half-t 0.35         6.9 [ 3.1, 11.1]    0.69 [ 0.60,  0.72]    38%       68%
%   half-t 0.10        89.7 [88.3, 90.6]    0.51 [ 0.45,  0.56]     3%        0%
%   half-normal 0.25   44.2 [36.9, 48.4]    0.45 [ 0.36,  0.49]     0%        3%
%   half-normal 0.10   80.0 [79.8, 80.1]   -0.44 [-0.46, -0.42]     0%        0%
%   half-normal 0.05   32.1 [31.9, 32.5]   -0.34 [-0.37, -0.32]     0%        0%
%Reading. For the two wide half-t rows both screens act, and Kish is the one
%with the wider margin: no half-t 0.50 set failed the k rule without failing
%Kish, and the k rule caught 28 of the 38 sets that Kish rejected (for half-t
%0.35: 13 of 27, and 2 sets failed k alone). The k of the weights is
%informative: positive and near or above the maximum for the heavy-tailed
%rows. Half-t 0.10 and half-normal 0.25 pass the row screens with a weight
%k near 0.5, which returns as the k of the influence values of their cells
%(the table function).
%THE NEGATIVE k OF THE TWO NARROW HALF-NORMAL ROWS HOLDS IN THIS
%PRIOR-PREDICTIVE LIMIT ONLY, where S is spread as under the prior. In a real
%fit the draws of the occasion effects sit around one realized set, the
%weights are a smooth, narrow function of S, and the k can be positive and
%large enough for the weight-k rule to bind for half-normal 0.05:
%  - the first live run of the refit test (2026-11-19; 12 participants, a
%    fit whose gate did not pass, so a description and no more) gave a weight
%    k of 0.13 for half-normal 0.10 (Kish 86.2%) and 0.55 for half-normal
%    0.05 (Kish 11.5%);
%  - the review's simulation of draws around one realized set of effects
%    (second pass, finding N1; realized SD 0.23, 24 sets of 8,000) gave, for
%    half-normal 0.05, a median k of 0.38 (10th to 90th percentile 0.16 to
%    0.51, maximum 0.78) with a median Kish of 9.8%, and for half-normal 0.10
%    a median k of -0.01 with a median Kish of 80%.
%A single set can also sit far from the medians of the table: the
%prior-predictive set the unit tests use has, for half-t 0.50, a Kish value
%above the third quartile and a k below the first quartile of this
%distribution (8.7% and 0.54 by the port,
%tests/fixtures/gamma_difftrt_sensitivity/design_evidence.txt). It is used
%because it isolates the Kish rule, not because it is typical.
%
%Reason codes of a row: quadrature_failed (detail: number of draws that
%failed a self-check), quadrature_unusable_draws (detail: number of draws
%the engine refused, for example a numerically singular statistic),
%identical_prior_engine_mismatch, kish_low, kish_unavailable,
%weight_khat_high, weight_khat_unavailable (detail: the estimator's reason),
%weights_constant_not_identical.
%
%--------------------------------------------------------------------------
%A DESCRIPTIVE COMPARISON, NOT A VERDICT: fitted_redraw_comparison_descriptive
%--------------------------------------------------------------------------
%The whole method rests on one premise: each stored draw of the occasion
%effects is an exact draw from its conditional distribution given everything
%else (the engine's header, section 1). If it holds, the stored occasion SDs
%and correlation of a draw are a draw from p(s1, s2, rho | S) under the
%FITTED prior, and so is theta_fitted_redraw, the redraw this function makes
%under the fitted prior. The two then have the same distribution. They are
%compared here, per stratum, for each of sd_occ(1), sd_occ(2) and cor_o, by
%three statistics: the mean, and the fraction of draws at or below each
%endpoint of the policy's default interval (2.5% and 97.5% at the default
%width), with the endpoints taken from the two samples pooled.
%  z_paired    the mean of the PER-DRAW DIFFERENCE (stored minus redraw; for
%              a fraction, the difference of the two indicators), over its
%              Monte Carlo standard error from psyrat_mcmc_precision on that
%              difference series in chain order.
%  z_separate  the difference of the two means over the root of the sum of
%              two squared standard errors: chain-aware for the stored side,
%              SD over root N for the redraw side.
%WHY TWO. z_separate is the form that was asked for. Its premise, that the
%redraw side is an independent sequence, does not hold in general: a redraw
%depends on S of its draw, S is autocorrelated along a chain, and for the
%same reason the two sides are positively dependent. Its standard error
%ignores both effects, which act in opposite directions. The standard error
%of the per-draw difference accounts for both, so z_paired is the statistic
%to read; z_separate is recorded beside it.
%WHAT IT IS NOT. No bound is set here and none is applied: the bound is the
%owner's to set. The record carries is_a_verdict = false, the comparison
%enters no row screen and no reason, and it never makes a row or a cell
%unavailable. On draws for which the premise holds by construction (the
%prior-predictive sets of the unit tests) the Python port gave absolute
%z_paired of at most 2.2 over 36 values; with the stored occasion SDs
%multiplied by 1.10 the two mean statistics were 12 to 15, and by 1.25, 29 to
%31 (design_evidence.txt, part 7).
%WHAT IS KNOWN ABOUT ITS NULL DISTRIBUTION, AND A CANDIDATE BOUND. In the
%second pass of the unit 8b statistical review (reviews/
%UNIT08B_REVIEW_STATS_pass2.md, adjudication (a); a toy in which the premise
%holds exactly, 4 chains of 2,000 draws, autocorrelation 0.5 and 0.85, 40
%replicates each; a simulation) z_paired had a standard deviation of 0.95 to
%1.19 and was slightly liberal in the tail at the stronger autocorrelation:
%of 720 values none exceeded 4.5 in absolute value and one exceeded 4 (4.21).
%z_separate had a standard deviation of about 0.5 for the means, and at the
%stronger autocorrelation missed a 10% error in the SDs that z_paired found
%in 94% of the replicates. THE REVIEWER'S SUGGESTION FOR A BOUND ON THE NINE
%VALUES IS 5, NOT 4.5, to leave margin at strong autocorrelation. It is
%recorded here as a CANDIDATE ONLY. No bound is in force, none is applied in
%this file, and the choice and what follows from a crossing are the owner's.
%
%--------------------------------------------------------------------------
%NUMBERS FROM THE POLICY
%--------------------------------------------------------------------------
%This file holds no threshold. It reads from psyrat_gamma_difftrt_policy:
%  P.sensitivity.alternative_priors, P.sensitivity.quantities
%  P.sensitivity.kish_fraction_min              (Spec 6: 10% of the draws)
%  P.sensitivity.weight_khat_max                (Spec 6: 0.7)
%  P.sensitivity.influence_khat_max             (Spec 6: 0.5)
%  P.sensitivity.ess_endpoint_min               (Spec 6: 1,000)
%  P.sensitivity.validation_influence_khat_max  (Ruling 2: 0.25)
%  P.sensitivity.quadrature_shell_max           (Spec 6: candidate 1e-6)
%  P.sensitivity.quadrature_logweight_change_max (Spec 6: candidate 1e-3)
%and, for the cells, the class tolerances P.gate.bounded and P.gate.positive.
%A policy that lacks one of them gives 'policy_incomplete:<field>'.
%The call psyrat_gamma_difftrt_sensitivity('policy_numbers',P) returns them
%with the list of what is missing; the table function uses it, so the two
%files cannot read the policy differently.
%
%Base MATLAB only. No global random stream. No state between calls.
%
% See also PSYRAT_GAMMA_DIFFTRT_SENSITIVITY_TABLE, PSYRAT_GAMMA_DIFFTRT_OCC_MARGINAL,
% PSYRAT_GAMMA_DIFFTRT_OCC_PRIOR_SET, PSYRAT_GAMMA_DIFFTRT_POLICY.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%---- service calls shared with the table function ---------------------------
%('policy_numbers',P)   -> rec = struct of the numbers, timing = cellstr of
%                          the policy fields that are missing or invalid
%('prior_list',REL,P)   -> rec = 1-by-7 prior list (fitted first), timing =
%                          '' or a reason
%('binding',REL,s)      -> rec = struct of fingerprints of the stored arrays
%                          the record is made from, timing = '' or a reason
%('content_digest',r)   -> rec = the content digest of record r (below,
%                          local_content_digest), timing = '' or a reason
if ischar(REL) || (isstring(REL) && isscalar(REL))
    timing = '';
    try
        switch lower(char(REL))
            case 'policy_numbers'
                [rec,timing] = local_policy_numbers(s);
            case 'prior_list'
                [rec,timing] = local_prior_list(s,policy_for_test);
            case 'binding'
                [rec,timing] = local_binding(s,policy_for_test);
            case 'content_digest'
                [rec,timing] = local_content_digest(s);
            otherwise
                rec = [];
                timing = 'unknown_service_call';
        end
    catch err
        rec = [];
        timing = ['building_block_error:service:' local_id(err)];
    end
    return
end

if nargin < 2 || isempty(s); s = 'all'; end
if nargin < 3; policy_for_test = []; end
if nargin < 4; engine_for_test = []; end

rec = local_empty_record();
timing = struct('seconds_total',NaN,'seconds_engine',NaN);

%---- 1. Is this a Gamma 15/16 result at all? --------------------------------
%The condition psyrat_dynrel_summary and the per-draw seam use.
if ~local_is_gamma_difftrt(REL)
    rec.status = 'not_applicable';
    rec.reasons = {'not_gamma_difftrt'};
    return
end
rec.analysis = REL.analysis;

%---- 2. Strata --------------------------------------------------------------
nstrata = 0;
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && ...
        isfield(REL.out,'labels')
    nstrata = numel(REL.out.labels);
end
if (ischar(s) || (isstring(s) && isscalar(s))) && strcmpi(s,'all')
    strata = 1:nstrata;
else
    strata = s;
end
if isempty(strata) || ~isnumeric(strata) || ~isvector(strata) || ~isreal(strata) || ...
        any(~isfinite(strata)) || any(strata ~= round(strata)) || ...
        any(strata < 1) || any(strata > nstrata)
    rec.status = 'unavailable';
    rec.reasons = {sprintf('bad_stratum_index:s must be ''all'' or integers in 1..%d',nstrata)};
    return
end
%double: an integer class (uint8(1), say) would make the seed arithmetic below
%saturate and give every stratum the same stream.
strata = double(reshape(strata,1,[]));

%---- 3. Policy --------------------------------------------------------------
policy_override = false;
P = [];
policy_reason = '';
try
    if isstruct(policy_for_test) && isscalar(policy_for_test)
        P = policy_for_test;
        policy_override = true;
    elseif ~isempty(policy_for_test)
        policy_reason = 'bad_test_seam:policy_for_test must be a scalar struct';
    else
        P = psyrat_gamma_difftrt_policy();
    end
catch err
    policy_reason = ['building_block_error:policy:' local_id(err)];
end
numbers = struct();
if isempty(policy_reason)
    try
        [numbers,missing] = local_policy_numbers(P);
        if ~isempty(missing)
            policy_reason = ['policy_incomplete:' strjoin(missing,',')];
        end
    catch err
        policy_reason = ['building_block_error:policy:' local_id(err)];
    end
end

%---- 4. Engine test seam ----------------------------------------------------
engine_override = false;
engine_opts = struct();
logw_factor = [];
if ~isempty(engine_for_test)
    engine_override = true;
    if isstruct(engine_for_test) && isscalar(engine_for_test) && ...
            all(ismember(fieldnames(engine_for_test),{'opts','logw_factor'}))
        if isfield(engine_for_test,'opts') && ~isempty(engine_for_test.opts)
            if isstruct(engine_for_test.opts) && isscalar(engine_for_test.opts)
                engine_opts = engine_for_test.opts;
            elseif isempty(policy_reason)
                policy_reason = 'bad_test_seam:engine_for_test.opts must be a scalar struct';
            end
        end
        if isfield(engine_for_test,'logw_factor')
            logw_factor = engine_for_test.logw_factor;
        end
    elseif isempty(policy_reason)
        policy_reason = 'bad_test_seam:engine_for_test must be a struct with opts and logw_factor';
    end
end

%---- 5. One record per stratum ----------------------------------------------
rec = repmat(local_empty_record(),1,numel(strata));
timing = repmat(timing,1,numel(strata));
for m = 1:numel(strata)
    t_total = tic;
    one = local_empty_record();
    one.analysis = REL.analysis;
    one.stratum = strata(m);
    one.policy_override = policy_override;
    one.engine_override = engine_override;
    seconds_engine = NaN;
    if ~isempty(policy_reason)
        one.status = 'unavailable';
        one.reasons = {policy_reason};
    else
        try
            [one,seconds_engine] = local_one_stratum(one,REL,strata(m),P,numbers, ...
                engine_opts,logw_factor);
        catch err
            %Anything unforeseen: an explicit unavailable record, never an error.
            one = local_empty_record();
            one.analysis = REL.analysis;
            one.stratum = strata(m);
            one.policy_override = policy_override;
            one.engine_override = engine_override;
            one.status = 'unavailable';
            one.reasons = {['building_block_error:sensitivity:' local_id(err)]};
        end
    end
    rec(m) = one;
    timing(m).seconds_engine = seconds_engine;
    timing(m).seconds_total = toc(t_total);
end
end

%=============================================================================
function [one,seconds_engine] = local_one_stratum(one,REL,s,P,numbers,engine_opts,logw_factor)
%The record of stratum s. Every early return leaves a complete record with a
%status and a reason.
seconds_engine = NaN;
out = REL.out;
one.versions = local_versions(P,numbers);

%---- (a) The fitted occasion count, from every source that offers one. ------
r = [];
r_reason = 'field_absent';
if isfield(out,'r_occ') && iscell(out.r_occ) && numel(out.r_occ) >= s
    r = out.r_occ{s};
    r_reason = 'empty';
    if isfield(out,'r_occ_reason') && iscell(out.r_occ_reason) && ...
            numel(out.r_occ_reason) >= s && ischar(out.r_occ_reason{s}) && ...
            ~isempty(out.r_occ_reason{s})
        r_reason = out.r_occ_reason{s};       %the capture's own reason
    end
end
r_ok = isnumeric(r) && isreal(r) && ndims(r) == 3 && size(r,3) == 2 && ...
    size(r,1) >= 1 && size(r,2) >= 1;
if ~r_ok && ~isempty(r) && strcmp(r_reason,'empty')
    r_reason = 'malformed';       %present, but not draws-by-occasions-by-2
end
src = struct('r_occ',NaN,'stan_data',NaN,'out_nocc',NaN);
if r_ok
    src.r_occ = size(r,2);
end
if isfield(out,'gamma_difftrt_design') && iscell(out.gamma_difftrt_design) && ...
        numel(out.gamma_difftrt_design) >= s && isstruct(out.gamma_difftrt_design{s}) && ...
        isscalar(out.gamma_difftrt_design{s}) && isfield(out.gamma_difftrt_design{s},'NOCC')
    v = out.gamma_difftrt_design{s}.NOCC;
    if isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v)
        src.stan_data = double(v);
    end
end
if isfield(out,'nocc') && isnumeric(out.nocc) && isreal(out.nocc) && ...
        isvector(out.nocc) && numel(out.nocc) >= s && isfinite(out.nocc(s))
    src.out_nocc = double(out.nocc(s));
end
one.occasion_count_sources = src;
counts = [src.r_occ src.stan_data src.out_nocc];
counts = counts(~isnan(counts));
if isempty(counts)
    one.status = 'unavailable';
    one.reasons = {'occasion_count_unavailable'};
    return
end
if any(counts ~= counts(1))
    one.status = 'unavailable';
    one.reasons = {sprintf('occasion_count_inconsistent:r_occ %g, Stan data %g, out.nocc %g', ...
        src.r_occ,src.stan_data,src.out_nocc)};
    return
end
one.nocc_fitted = counts(1);
if counts(1) ~= 2
    %The rows are defined for two fitted occasion levels and for nothing else.
    one.status = 'not_applicable';
    one.reasons = {sprintf('fitted_occasion_levels:%g',counts(1))};
    return
end
one.applicable = true;
if ~r_ok
    one.status = 'unavailable';
    one.reasons = {['occasion_effects_unavailable:' r_reason]};
    return
end
if any(~isfinite(r(:)))
    one.status = 'unavailable';
    one.reasons = {'occasion_effects_unavailable:nonfinite'};
    return
end
r = double(r);
N = size(r,1);

%---- (b) Chain order. The one sanctioned route; it also proves that the -----
%index belongs to this stratum's stored draws.
[~,ok,why] = psyrat_gamma_difftrt_chainorder_field(out,'r_occ',s);
if ~ok
    one.status = 'unavailable';
    one.reasons = {['chain_order_unavailable:' why]};
    return
end
index = out.draw_index{s};
perm = double(index.perm(:));
one.ndraws = N;
one.nchains = double(index.nchains);
one.niter = double(index.niter);

%---- (c) The stored draws the table will replace must match the index. ------
[sd_occ,ok1] = local_stored(out,'sd_occ',s);
[cor_o,ok2] = local_stored(out,'cor_o',s);
if ~ok1 || ~ok2 || ~isequal(size(sd_occ),[N 2]) || ~isequal(size(cor_o),[N 1]) || ...
        numel(perm) ~= N
    one.status = 'unavailable';
    one.reasons = {'stored_draws_inconsistent'};
    return
end

%---- (d) Priors: the stored fitted prior, then the policy's alternatives. ---
[priors,why] = local_prior_list(REL,P);
if ~isempty(why)
    one.status = 'unavailable';
    one.reasons = {why};
    return
end
one.fitted_prior = priors(1);
one.alternatives = priors(2:end);
J = numel(priors) - 1;
same = false(1,J);
for j = 1:J
    same(j) = strcmp(priors(j+1).family,priors(1).family) && ...
        priors(j+1).scale == priors(1).scale && ...
        priors(j+1).tail_scale == priors(1).tail_scale && priors(j+1).lkj == priors(1).lkj;
end
one.identical_to_fitted = same;

%---- (e) The seed and the uniforms (header, "THE UNIFORMS"). ----------------
if ~isfield(REL,'seed') || ~isnumeric(REL.seed) || ~isscalar(REL.seed) || ...
        ~isreal(REL.seed) || ~isfinite(REL.seed) || REL.seed < 0 || ...
        REL.seed ~= round(REL.seed) || REL.seed > 2^53
    one.status = 'unavailable';
    one.reasons = {'seed_unavailable'};
    return
end
acode = 15;
if strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt'); acode = 16; end
stream_seed = mod(double(REL.seed) + 1000003*s + 15485863*acode,2^32);
stream = RandStream('mt19937ar','Seed',stream_seed);
Uc = rand(stream,N,3);            %one row per draw, in chain order
U = Uc(perm,:);                   %the same numbers in the stored order
one.seed = struct('stored_seed',double(REL.seed),'stratum',s,'analysis_code',acode, ...
    'stream_seed',stream_seed,'generator','mt19937ar', ...
    'derivation','mod(stored_seed + 1000003*stratum + 15485863*analysis_code, 2^32)', ...
    'layout','rand(stream,N,3), rows in chain order, passed to the engine as Uc(perm,:)');

%---- (f) The sufficient statistic of the occasion effects. ------------------
%S = O'*O with O the 2-by-2 matrix of occasion effects of the draw (rows are
%occasions, columns are events), level mean included (the engine's header,
%section 1c). The fourth column is 1 - r^2 without cancellation: for two
%occasions det(O)^2/(S11*S22).
S11 = sum(r(:,:,1).^2,2);
S22 = sum(r(:,:,2).^2,2);
S12 = sum(r(:,:,1).*r(:,:,2),2);
detO = r(:,1,1).*r(:,2,2) - r(:,2,1).*r(:,1,2);
S = [S11, S22, S12, detO.^2./(S11.*S22)];

%---- (g) The engine. Its two tolerances are the policy's. -------------------
opts = struct('tol_shell',numbers.quadrature_shell_max, ...
    'tol_logm',numbers.quadrature_logweight_change_max);
names = fieldnames(engine_opts);
for k = 1:numel(names)
    opts.(names{k}) = engine_opts.(names{k});     %test seam only
end
t_engine = tic;
try
    R = psyrat_gamma_difftrt_occ_marginal(S,2,rmfield(priors,{'label','role'}),U,opts);
catch err
    one.status = 'unavailable';
    one.reasons = {['building_block_error:occ_marginal:' local_id(err)]};
    return
end
seconds_engine = toc(t_engine);

logw = R.logw;
if ~isempty(logw_factor)
    %Test seam: planted log weights, added before any statistic is formed.
    if isnumeric(logw_factor) && isreal(logw_factor) && isequal(size(logw_factor),size(logw))
        logw = logw + logw_factor;
    else
        one.status = 'unavailable';
        one.reasons = {'bad_test_seam:logw_factor must be N-by-6'};
        return
    end
end
%An alternative that IS the fitted prior: exact zeros, by construction, not
%by trusting two quadrature columns to be equal bit for bit. What the engine
%returned for it is kept as a check of the engine (step h).
computed = R.quad.reason == 0;
identical_max = NaN(1,J);
for j = find(same)
    engine_column = R.logw(computed,j);
    if ~isempty(engine_column)
        identical_max(j) = max(abs(engine_column));
        if any(isnan(engine_column)); identical_max(j) = NaN; end   %max hides NaN
    end
    logw(:,j) = 0;
end
one.logw = logw;
%theta holds the engine's redraw for every alternative, an identical one
%included; the table does not use the redraw of an identical alternative.
one.theta = R.theta(:,:,2:end);
one.theta_fitted_redraw = R.theta(:,:,1);

%---- (h) The quadrature record. ---------------------------------------------
q = struct();
q.draw_reason = uint8(R.quad.reason);                  %engine code per draw
q.reason_legend = R.quad.reason_legend;
q.ok_weight = R.quad.ok_weight;                        %N-by-6 logical
%A draw the engine refused (reason not 0) has no self-check to fail; it is
%counted once, as unusable. A flagged draw is one that was computed and
%failed a self-check for the fitted prior or for alternative j.
q.n_unusable = nnz(~computed);
q.n_flagged_fitted = nnz(~R.quad.ok(:,1) & computed);
q.n_flagged = sum(~R.quad.ok_weight & computed,1);     %1-by-6
q.max_shell = max(R.quad.shell,[],1);                  %1-by-7, fitted first
q.max_abs_dlogm = max(abs(R.quad.dlogm),[],1);         %1-by-7
q.max_abs_dlogw = max(abs(R.quad.dlogw),[],1);         %1-by-6
q.tol_shell = opts.tol_shell;
q.tol_logweight_change = opts.tol_logm;
%Check of the engine for an alternative identical to the fitted prior: the
%largest absolute log weight the engine itself returned (NaN for the other
%alternatives), and whether it is within the tolerance of a log weight.
q.identical_logw_max_abs = identical_max;
q.identical_ok = ~same | (isfinite(identical_max) & identical_max <= opts.tol_logm);
q.log_norm_sd = R.quad.log_norm_sd;
q.log_norm_lkj = R.quad.log_norm_lkj;
q.engine_options = R.quad.options;
one.quad = q;

%---- (i) The row screens. ---------------------------------------------------
%Chain order, once: the stored positions 1..N put in chain order with the
%verified draw index. order is iterations by chains and holds the stored row
%of each iteration of each chain, so x(order) is a stored series in chain
%order.
binding = struct('stratum',s);
binding.order_source = out.b{s};
[order,order_ok,order_why] = psyrat_gamma_difftrt_chainorder((1:N)',index,binding);
if order_ok && numel(order) ~= N
    order_ok = false;
    order_why = 'order_length_mismatch';
end
rows = repmat(local_empty_row(),1,J);
for j = 1:J
    row = local_empty_row();
    row.label = priors(j+1).label;
    row.identical_to_fitted = same(j);
    reasons = {};

    %quadrature: every draw computed, and clean for the fitted prior and for j
    row.c_quadrature = q.n_unusable == 0 && q.n_flagged(j) == 0;
    if q.n_unusable > 0
        reasons{end+1} = sprintf('quadrature_unusable_draws:%d',q.n_unusable); %#ok<AGROW>
    end
    if q.n_flagged(j) > 0
        reasons{end+1} = sprintf('quadrature_failed:%d',q.n_flagged(j)); %#ok<AGROW>
    end
    if ~q.identical_ok(j)
        %the engine's two columns for one and the same prior disagree
        row.c_quadrature = false;
        reasons{end+1} = 'identical_prior_engine_mismatch'; %#ok<AGROW>
    end

    %weights, scaled by their largest so that exp cannot overflow
    lw = logw(:,j);
    w = exp(lw - max(lw));
    row.mean_weight = mean(exp(lw));    %near 1 under the fitted posterior
    row.kish_ess = sum(w)^2/sum(w.^2);
    row.kish_fraction = row.kish_ess/N;
    row.c_kish = isfinite(row.kish_fraction) && ...
        row.kish_fraction >= numbers.kish_fraction_min;
    if ~isfinite(row.kish_fraction)
        reasons{end+1} = 'kish_unavailable'; %#ok<AGROW>
    elseif ~row.c_kish
        reasons{end+1} = 'kish_low'; %#ok<AGROW>
    end

    %weight k, on the weights in chain order
    row.weights_constant = all(isfinite(lw)) && max(lw) == min(lw);
    if row.weights_constant
        row.weight_khat_reason = 'constant_weights';
        %Equal weights pass only for the identity row (header). For any other
        %alternative they are a failure of their own.
        row.c_weight_khat = same(j);
        if ~same(j)
            reasons{end+1} = 'weights_constant_not_identical'; %#ok<AGROW>
        end
    else
        kreason = 'nonfinite_weights';
        khat = NaN;
        if all(isfinite(w))
            if order_ok
                [khat,info] = psyrat_pareto_khat(w(order),'right');
                kreason = info.reason;
            else
                kreason = ['chain_order_unavailable:' order_why];
            end
        end
        row.weight_khat = khat;
        row.weight_khat_reason = kreason;
        row.c_weight_khat = isfinite(khat) && khat < numbers.weight_khat_max;
        if ~isfinite(khat)
            reasons{end+1} = ['weight_khat_unavailable:' kreason]; %#ok<AGROW>
        elseif ~row.c_weight_khat
            reasons{end+1} = 'weight_khat_high'; %#ok<AGROW>
        end
    end
    row.available = row.c_quadrature && row.c_kish && row.c_weight_khat;
    row.reasons = reasons;
    rows(j) = row;
end
one.rows = rows;

%---- (i2) The descriptive comparison of the stored occasion SDs and ---------
%correlation with the redraw under the fitted prior (header). Recorded only:
%it enters no screen above and no reason.
one.fitted_redraw_comparison_descriptive = local_fitted_redraw_comparison( ...
    [sd_occ, cor_o],one.theta_fitted_redraw,order,order_ok,order_why,P);

%---- (j) Bindings, for the table function's staleness check. ----------------
[one.binding,why] = local_binding(REL,s);
if ~isempty(why)
    one.status = 'unavailable';
    one.reasons = {why};
    return
end

%---- (k) The content digest, for the table function's content check. --------
%The bindings above tie the record to the result it was made from; this ties
%the record to its own contents, so that a record whose redraws, log weights,
%row screens or identity flags were changed after this point is refused
%('record_stale:content'). Taken last, when every field it covers is final.
[one.content_digest,why] = local_content_digest(one);
if ~isempty(why)
    one.status = 'unavailable';
    one.reasons = {why};
    return
end
one.status = 'computed';
one.reasons = {};
end

%=============================================================================
function rec = local_empty_record()
%One record with every field present. FIELDS:
% schema                 'psyrat_gamma_difftrt_sensitivity_record/1'
% status, reasons        see the header
% applicable             true when the stratum has two fitted occasion levels
% analysis, stratum
% ndraws, nchains, niter the chain grid of the draw index
% nocc_fitted, occasion_count_sources
% fitted_prior           struct: family, scale, tail_scale, lkj, label, role
% alternatives           1-by-6 struct array, same fields, policy order
% identical_to_fitted    1-by-6 logical
% logw                   N-by-6, stored draw order
% theta                  N-by-3-by-6 redraws [s1 s2 rho], stored draw order
% theta_fitted_redraw    N-by-3, the redraw under the fitted prior
% fitted_redraw_comparison_descriptive
%                        the stored occasion SDs and correlation against
%                        theta_fitted_redraw (header; recorded, not a verdict)
% quad                   the quadrature record (local_one_stratum, step h)
% rows                   1-by-6 struct array of row screens (local_empty_row)
% seed                   how the uniforms were made
% binding                fingerprints of the stored arrays the record uses
% versions               policy version and date, the numbers read from the
%                        policy, the engine's name, and the schema
% policy_override, engine_override   a test seam was used
% content_digest         SHA-256 (psyrat_canonical_digest) of theta, logw,
%                        rows and identical_to_fitted, taken when the record
%                        was made (local_content_digest). '' for a record
%                        that was not computed.
% summary_closure_hash   EMPTY ON PURPOSE. Unit 9 writes here the hash of the
%                        summary-side closure the record was made under and
%                        makes the table report record_stale:summary_closure
%                        on a mismatch, so that a record made by other code
%                        is recognized as stale. Nothing in this file
%                        computes it. An empty value means "not certified",
%                        never "verified".
rec = struct('schema','psyrat_gamma_difftrt_sensitivity_record/1', ...
    'status','unavailable','reasons',{{}},'applicable',false, ...
    'analysis','','stratum',NaN,'ndraws',NaN,'nchains',NaN,'niter',NaN, ...
    'nocc_fitted',NaN, ...
    'occasion_count_sources',struct('r_occ',NaN,'stan_data',NaN,'out_nocc',NaN), ...
    'fitted_prior',[],'alternatives',[],'identical_to_fitted',[], ...
    'logw',[],'theta',[],'theta_fitted_redraw',[], ...
    'fitted_redraw_comparison_descriptive',[],'quad',[], ...
    'rows',local_empty_row(),'seed',[],'binding',[],'versions',[], ...
    'policy_override',false,'engine_override',false, ...
    'content_digest','', ...
    'summary_closure_hash',[], ...
    'summary_closure_hash_note',['EMPTY ON PURPOSE: to be written by the unit that ' ...
    'issues the inference certificate. Empty means not certified, never verified.']);
rec.rows = rec.rows([]);     %no rows until they are computed
end

function c = local_fitted_redraw_comparison(stored,redraw,order,order_ok,order_why,P)
%Stored [sd_occ(1) sd_occ(2) cor_o] against the redraw under the fitted prior
%(header, "A DESCRIPTIVE COMPARISON, NOT A VERDICT"). Rows of every 3-by-3
%array are the three parameters; columns are the mean, the fraction at or
%below the pooled lower endpoint, and the fraction at or below the pooled
%upper endpoint. Never throws: a failure is available = false with a reason.
c = struct('note',['DESCRIPTIVE RECORD, NOT A VERDICT. If each stored draw of the ' ...
    'occasion effects is an exact conditional draw, the stored occasion SDs and ' ...
    'correlation and their redraw under the fitted prior have the same distribution. ' ...
    'No bound is set or applied here, and nothing here makes a row or a cell unavailable.'], ...
    'is_a_verdict',false,'available',false,'reason','', ...
    'parameters',{{'sd_occ_1','sd_occ_2','cor_o'}}, ...
    'statistics',{{'mean','fraction_at_or_below_pooled_lower_endpoint', ...
    'fraction_at_or_below_pooled_upper_endpoint'}}, ...
    'probabilities',[NaN NaN],'pooled_endpoints',NaN(3,2), ...
    'stored',NaN(3,3),'redraw',NaN(3,3),'difference',NaN(3,3), ...
    'se_paired',NaN(3,3),'z_paired',NaN(3,3), ...
    'se_stored_chain_aware',NaN(3,3),'se_redraw_independent',NaN(3,3), ...
    'z_separate',NaN(3,3));
try
    N = size(stored,1);
    if ~order_ok
        c.reason = ['chain_order_unavailable:' order_why];
        return
    end
    if ~isequal(size(stored),[N 3]) || ~isequal(size(redraw),[N 3]) || ...
            any(~isfinite(stored(:))) || any(~isfinite(redraw(:)))
        c.reason = 'nonfinite_or_missing_draws';
        return
    end
    %The endpoints of the policy's default interval (no number of this file).
    edge = (1 - P.default_selection.CI)/2;
    c.probabilities = [edge, 1 - edge];
    for k = 1:3
        x = stored(:,k);
        y = redraw(:,k);
        qk = quantile([x; y],c.probabilities);     %pooled: symmetric in the two samples
        c.pooled_endpoints(k,:) = qk;
        for m = 1:3
            if m == 1
                a = x; b = y;
            else
                a = double(x <= qk(m-1)); b = double(y <= qk(m-1));
            end
            d = a - b;
            c.stored(k,m) = mean(a);
            c.redraw(k,m) = mean(b);
            c.difference(k,m) = mean(d);
            %paired: the chain-aware standard error of the per-draw difference
            se = local_chain_se(d,order);
            c.se_paired(k,m) = se;
            if isfinite(se) && se > 0
                c.z_paired(k,m) = mean(d)/se;
            end
            %separate: chain-aware for the stored side, SD over root N for the
            %redraw side (see the header on why this is the weaker form)
            sa = local_chain_se(a,order);
            sb = std(b)/sqrt(N);
            c.se_stored_chain_aware(k,m) = sa;
            c.se_redraw_independent(k,m) = sb;
            if isfinite(sa) && isfinite(sb) && (sa > 0 || sb > 0)
                c.z_separate(k,m) = (mean(a) - mean(b))/sqrt(sa^2 + sb^2);
            end
        end
    end
    c.available = true;
catch err
    c.available = false;
    c.reason = ['building_block_error:fitted_redraw_comparison:' local_id(err)];
end
end

function se = local_chain_se(x,order)
%Chain-aware Monte Carlo standard error of the mean of a series given in the
%stored draw order (psyrat_mcmc_precision on x(order), iterations by chains).
%NaN when the kernel gives none (for example a chain in which x is constant).
se = NaN;
try
    r = psyrat_mcmc_precision(x(order),'tail','none');
    se = r.mcse_mean;
catch
    %left unavailable
end
end

function row = local_empty_row()
row = struct('label','','identical_to_fitted',false,'available',false, ...
    'reasons',{{}},'c_quadrature',false,'c_kish',false,'c_weight_khat',false, ...
    'kish_ess',NaN,'kish_fraction',NaN,'weight_khat',NaN,'weight_khat_reason','', ...
    'weights_constant',false,'mean_weight',NaN);
end

function v = local_versions(P,numbers)
v = struct('record_schema','psyrat_gamma_difftrt_sensitivity_record/1', ...
    'policy_version',NaN,'policy_date','', ...
    'engine','psyrat_gamma_difftrt_occ_marginal','policy_numbers',numbers);
if isfield(P,'version') && isnumeric(P.version) && isscalar(P.version)
    v.policy_version = double(P.version);
end
if isfield(P,'date') && ischar(P.date)
    v.policy_date = P.date;
end
end

function [numbers,missing] = local_policy_numbers(P)
%The numbers this unit reads from the policy, and the names of those the
%policy does not hold as a finite real scalar (as a positive number where the
%rule needs one). Nothing is defaulted: a missing number is reported.
numbers = struct();
missing = {};
if ~isstruct(P) || ~isscalar(P)
    missing = {'policy'};
    return
end
want = { ...
    'kish_fraction_min',                {'sensitivity','kish_fraction_min'}; ...
    'weight_khat_max',                  {'sensitivity','weight_khat_max'}; ...
    'influence_khat_max',               {'sensitivity','influence_khat_max'}; ...
    'ess_endpoint_min',                 {'sensitivity','ess_endpoint_min'}; ...
    'validation_influence_khat_max',    {'sensitivity','validation_influence_khat_max'}; ...
    'quadrature_shell_max',             {'sensitivity','quadrature_shell_max'}; ...
    'quadrature_logweight_change_max',  {'sensitivity','quadrature_logweight_change_max'}; ...
    'bounded_mcse_abs_max',             {'gate','bounded','mcse_abs_max'}; ...
    'positive_mcse_rel_mean_max',       {'gate','positive','mcse_rel_mean_max'}; ...
    'positive_mcse_rel_sd_max',         {'gate','positive','mcse_rel_sd_max'}};
for k = 1:size(want,1)
    v = P;
    path = want{k,2};
    found = true;
    for d = 1:numel(path)
        if isstruct(v) && isscalar(v) && isfield(v,path{d})
            v = v.(path{d});
        else
            found = false;
            break
        end
    end
    %Inf and 0 are admitted: a test moves one rule out of the way with them.
    %Not for the two quadrature tolerances, which the engine accepts only as
    %finite positive numbers.
    usable = found && isnumeric(v) && isscalar(v) && isreal(v) && ~isnan(v) && v >= 0;
    if usable && strncmp(want{k,1},'quadrature_',11)
        usable = isfinite(v) && v > 0;
    end
    if usable
        numbers.(want{k,1}) = double(v);
    else
        missing{end+1} = strjoin(path,'.'); %#ok<AGROW>
    end
end
%The two lists.
lists = {'alternative_priors',{'family','df','scale'}; ...
    'quantities',{'name','class','reltype','gated_name'}};
for k = 1:size(lists,1)
    okl = isfield(P,'sensitivity') && isstruct(P.sensitivity) && isscalar(P.sensitivity) && ...
        isfield(P.sensitivity,lists{k,1}) && isstruct(P.sensitivity.(lists{k,1})) && ...
        ~isempty(P.sensitivity.(lists{k,1})) && ...
        all(isfield(P.sensitivity.(lists{k,1}),lists{k,2}));
    if ~okl
        missing{end+1} = ['sensitivity.' lists{k,1}]; %#ok<AGROW>
    end
end
end

function [priors,why] = local_prior_list(REL,P)
%1-by-(1+J) prior list for the engine: the STORED fitted prior first, then the
%policy's alternatives with the fitted tail scale and LKJ shape. Each element
%also has a display label and a role.
priors = [];
why = '';
if ~isstruct(REL) || ~isscalar(REL) || ~isfield(REL,'priors') || ...
        ~isstruct(REL.priors) || ~isscalar(REL.priors) || ~isfield(REL.priors,'gamma')
    why = 'prior_fields_unavailable:REL.priors.gamma is absent';
    return
end
gp = REL.priors.gamma;
try
    %Validates family, scale, tail scale and LKJ shape; element 1 is the
    %fitted prior. Its own list of alternatives is not used: the policy's is.
    stored = psyrat_gamma_difftrt_occ_prior_set(gp);
catch err
    why = ['prior_fields_unavailable:' local_id(err)];
    return
end
fitted = stored(1);
priors = fitted;
alt = P.sensitivity.alternative_priors;
for j = 1:numel(alt)
    fam = alt(j).family;
    if isstring(fam) && isscalar(fam); fam = char(fam); end
    engine_family = '';
    if ischar(fam) && strcmp(fam,'half_t') && isequal(alt(j).df,3)
        engine_family = 'halft3';
    elseif ischar(fam) && strcmp(fam,'half_normal')
        engine_family = 'halfnormal';
    end
    if isempty(engine_family)
        priors = [];
        why = sprintf(['policy_incomplete:sensitivity.alternative_priors(%d) is not ' ...
            'half_t with df 3 or half_normal'],j);
        return
    end
    try
        g = gp;
        g.dynamic_trt_occ_sd_family = engine_family;
        g.dynamic_trt_occ_sd_scale = alt(j).scale;
        info = psyrat_gamma_difftrt_occ_prior(g);     %validates the scale, makes the label
    catch err
        priors = [];
        why = sprintf('policy_incomplete:sensitivity.alternative_priors(%d):%s',j,local_id(err));
        return
    end
    priors(j+1) = struct('family',info.family,'scale',double(info.scale), ...
        'tail_scale',fitted.tail_scale,'lkj',fitted.lkj,'label',info.label, ...
        'role','alternative'); %#ok<AGROW>
end
end

function [b,why] = local_binding(REL,s)
%Fingerprints of the stored arrays a record is made from or is later applied
%to, by the fingerprint function of the capture (the fourth output of
%psyrat_gamma_difftrt_chainorder, which reads its binding argument alone):
%[numel rows h1 h2], sensitive to values and to row order. The table function
%recomputes them and refuses a record whose fingerprints differ.
b = struct('b',[],'r_occ',[],'sd_occ',[],'cor_o',[],'perm',[]);
why = '';
out = REL.out;
names = {'b','r_occ','sd_occ','cor_o'};
for k = 1:numel(names)
    [v,ok] = local_stored(out,names{k},s);
    if ~ok
        why = ['stored_draws_inconsistent:' names{k}];
        return
    end
    [~,~,~,fp] = psyrat_gamma_difftrt_chainorder([],[],struct('order_source',v));
    b.(names{k}) = fp;
end
if isfield(out,'draw_index') && iscell(out.draw_index) && numel(out.draw_index) >= s && ...
        isstruct(out.draw_index{s}) && isfield(out.draw_index{s},'perm')
    [~,~,~,fp] = psyrat_gamma_difftrt_chainorder([],[], ...
        struct('order_source',double(out.draw_index{s}.perm(:))));
    b.perm = fp;
else
    why = 'chain_order_unavailable:field_absent:draw_index';
end
end

function [d,why] = local_content_digest(r)
%The content digest of a record: psyrat_canonical_digest (an exact SHA-256 of
%the bit patterns; its header) of the four fields from which the table
%function takes its numbers without recomputing them:
%  theta                the redraws the alternative rows are computed from
%  logw                 the log importance weights
%  rows                 the row screens (Kish, weight k, quadrature, reasons)
%  identical_to_fitted  which rows are given unit weights and the stored draws
%WHAT IS LEFT OUT, AND WHY. Everything the table checks in another way (the
%bindings, the priors, the seed, the policy and engine settings, the shapes),
%everything the table does not read for a number (the quadrature record, the
%descriptive comparison, theta_fitted_redraw), and the two fields that
%psyrat_gamma_difftrt_finalize writes into every record AFTER it is made
%(summary_closure_hash and summary_closure_hash_note). Covering a field that
%is written later would make every finalized record stale.
%Returns '' and a reason when the record lacks one of the four fields.
d = '';
why = '';
if ~isstruct(r) || ~isscalar(r) || ~all(isfield(r,{'theta','logw','rows','identical_to_fitted'}))
    why = 'content_unreadable';
    return
end
%Assigned field by field, not with struct(name,value,...), which would turn
%a cell-array value into a struct array instead of storing it.
c = struct();
c.theta = r.theta;
c.logw = r.logw;
c.rows = r.rows;
c.identical_to_fitted = r.identical_to_fitted;
d = psyrat_canonical_digest(c);
end

function [v,ok] = local_stored(out,name,s)
%Stored draws of one field of stratum s as a numeric array (cell2mat when the
%field holds the num2cell form, as psyrat_dynrel_summary reads it).
v = [];
ok = false;
if ~isfield(out,name) || ~iscell(out.(name)) || numel(out.(name)) < s
    return
end
v = out.(name){s};
if iscell(v)
    try
        v = cell2mat(v);
    catch
        v = [];
        return
    end
end
ok = isnumeric(v) && isreal(v) && ~isempty(v);
if ok
    v = double(v);
end
end

function tf = local_is_gamma_difftrt(REL)
%Mirror of the condition of psyrat_gamma_difftrt_reported_draws.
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
