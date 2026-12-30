function T = psyrat_gamma_difftrt_sensitivity_table(REL,s,sel,rec,opts)
%PSYRAT_GAMMA_DIFFTRT_SENSITIVITY_TABLE Prior-sensitivity rows of Gamma 15/16 for one selection.
%
%  T = psyrat_gamma_difftrt_sensitivity_table(REL,s,sel,rec,opts)
%
%The view-time half of the sensitivity rows. psyrat_gamma_difftrt_sensitivity
%made, once per fit, a record with the importance weights and the redrawn
%occasion SDs and correlation under six alternative priors. This function
%turns that record into the printed table for the selection a user has made:
%seven rows (the fitted prior and the six alternatives) of fifteen cells,
%each cell a posterior mean with the two endpoints of its equal-tailed
%interval (specification, "P5 in detail", "What the product prints"). It
%refits nothing and never needs the record to be made again.
%
%INPUTS
%  REL   the fitted result (analysis 15 or 16, Gamma family, SD scale). Read
%        only.
%  s     the stratum (scalar index).
%  sel   the selection; a scalar struct or []. Every field is optional:
%          CI               interval width. Default: the policy's (0.95).
%          obs, nocc        the D-study projection. Default: the policy's
%                           ([] and [], production's trial-count rule and
%                           one occasion).
%          surface_target   passed to the summary; absent means its default.
%        Any other field is refused ('bad_selection'). The table always
%        holds the generalizability and the dependability coefficient of all
%        three universes, so there is no coefficient kind to select.
%  rec   the record of this stratum, or [] to read
%        REL.out.gamma_difftrt_sensitivity{s}. A record is never computed
%        here: without one the status is 'record_missing'.
%  opts  optional scalar struct:
%          return_draws  true adds to every computed cell the per-draw
%                        values and the normalized weights, in the stored
%                        draw order (the validation needs them to form its
%                        indicator statistic). Default false.
%          policy        TEST SEAM: a policy struct that replaces
%                        psyrat_gamma_difftrt_policy. A table made with it
%                        has status 'test_override', never 'completed'.
%          unbound_record_for_test
%                        TEST SEAM: true accepts a record whose contents no
%                        longer match its content digest (a test that
%                        replaces the redraw on purpose, such as the
%                        negative control of the refit validation). A table
%                        made with it has status 'test_override', never
%                        'completed'.
%
%NEVER THROWS for any input. Damage becomes a status and a reason.
%
%--------------------------------------------------------------------------
%OUTPUT: scalar struct T
%--------------------------------------------------------------------------
%  T.status     'completed'       the table was computed from a record that
%                                 belongs to this result. Single rows and
%                                 cells may still be unavailable.
%               'not_applicable'  not a Gamma 15/16 result, or the stratum
%                                 does not have two fitted occasion levels
%               'record_missing'  no record was found
%               'record_stale'    the record was made from other draws,
%                                 another prior, another seed, another policy
%                                 version or other engine settings, or its
%                                 own contents (redraws, log weights, row
%                                 screens, identity flags) no longer match
%                                 the content digest stored when it was made
%                                 ('record_stale:content'; a record without a
%                                 digest is stale for the same reason)
%               'unavailable'     the record says the rows cannot be
%                                 computed, or the fitted row could not be
%                                 formed here
%               'bad_selection'   sel or s is not usable
%               'test_override'   a test seam was used (here or in the record)
%  T.complete   true only for status 'completed'. A consumer that presents
%               sensitivity rows must check it: a missing or stale record is
%               never a completed sensitivity analysis (specification,
%               "Product-side availability", last bullet).
%  T.reasons    cellstr of 'code' or 'code:detail'
%  T.selection  the selection as resolved: CI, obs_ev (trials per event),
%               nocc (occasions of the projection), surface_target
%  T.quantities the fifteen quantities of the policy (name, class, reltype)
%  T.rows       1-by-7 struct array; row 1 is the fitted prior. Empty only
%               when even the policy's lists could not be read.
%     label, role ('fitted' or 'alternative'), prior, identical_to_fitted
%     available   the row may be shown
%     reasons     machine-readable reasons when it may not
%     text        '' or 'not estimable by reweighting (<reasons>)'
%     kish_fraction, kish_ess, weight_khat, weights_constant, mean_weight,
%     c_quadrature, c_kish, c_weight_khat     the row screens, from the record
%     cells       1-by-15 struct array (empty for a row that is unavailable
%                 for a reason that makes its cells meaningless):
%        name, class
%        estimate   [mean lower upper], always the computed numbers
%        printed    the same when the cell may be shown, [NaN NaN NaN] when
%                   it may not
%        available, reasons, text  as for a row
%        sd         weighted posterior SD
%        mcse       Monte Carlo standard error of the mean (ratio estimator)
%        ess_lower, ess_upper      effective sample size of the weighted
%                   indicator at each endpoint
%        fraction_lower, fraction_upper, se_fraction_lower,
%        se_fraction_upper         the weighted fraction of draws at or
%                   below each endpoint and its standard error
%        khat_influence            k of the absolute centered influence values
%        khat_class 'below_validation_bound', 'printed_not_gated',
%                   'at_or_above_maximum' or 'unavailable' (Ruling 2; below)
%        c_mcse, c_ess_lower, c_ess_upper, c_khat   each rule, true = passed
%        draws, weights            only with opts.return_draws
%  T.policy_version, T.record_schema, T.closure_hash_verified (true when
%  the record carries the summary-side digest of the code it was made under
%  and that digest equals the installed one; false for a record without a
%  digest, which is "not certified", never "verified"). A record whose
%  digest differs from the installed summary certificate was made by other
%  summary code: 'record_stale' with the reason 'record_stale:summary_closure'
%  (psyrat_gamma_difftrt_certificate; specification 3.4).
%  T.fitted_redraw_comparison_descriptive
%               the record's comparison of the stored occasion SDs and
%               correlation with their redraw under the fitted prior, copied
%               unchanged (see psyrat_gamma_difftrt_sensitivity). A record,
%               NOT A VERDICT: it carries is_a_verdict = false, no bound is
%               applied to it, and nothing in this function reads it.
%  T.fit_qualification_present, T.fit_qualification_as_stored
%               whether the result holds REL.out.conv.
%               gamma_difftrt_qualification, the stored qualification of the
%               FIT, and that struct copied unchanged. The field is written
%               by psyrat_gamma_difftrt_finalize.m (unit 6 of the Gamma 15/16
%               release work, merged on the feature branch at d8ae2e0); a
%               result fitted before that unit, or by code without it, has
%               none, and the copy is then absent, not broken. It is here
%               so that a display can show the rows together with
%               whether the fit itself is qualified. [] when the result has
%               none. NOTHING HERE DEPENDS ON IT: not the status, not a row,
%               not a cell. A completed table says the rows were computed
%               from a record that belongs to the result; it says nothing
%               about the fit.
%
%--------------------------------------------------------------------------
%HOW THE REDRAW ENTERS THE PRODUCTION CALCULATORS
%--------------------------------------------------------------------------
%For alternative j the result is copied (a shallow copy: MATLAB copies an
%array only when it is written) and two stored fields of stratum s are
%replaced, in the stored draw order and in the stored container form:
%     out.sd_occ{s}  <-  the redrawn [s1 s2]        (record.theta(:,1:2,j))
%     out.cor_o{s}   <-  the redrawn rho            (record.theta(:,3,j))
%The copy is then given to psyrat_gamma_difftrt_reported_draws, the per-draw
%seam the gate uses, with the selection. Everything else is production's by
%construction: the trial-count rule, the occasion count of the projection,
%the surface target, the reference profile, the formulas. From its records
%the table takes, by the names the policy lists (gated_name),
%     surface.<CE|CS|CES>.reference.<G|D>   the six coefficients
%     varcomp.sigma^2_o,1(0), ...,2(0), ..._delta(0)   the occasion components
%The seam is called with ngrid = 2. The reference profile and the variance
%table do not depend on the grid (the seam itself checks grid independence of
%the reference), and two nodes per axis is the cheapest grid the gate admits.
%
%THE SIX SEMs are not among the seam's records ("the group surface stores no
%SEM"). The surface calculator forms them per draw and returns them in its
%second output, so they are taken from a direct call of
%psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls at the reference profile,
%with the arguments the seam builds (the same stored arrays read the same
%way) and the settings the seam RETURNED for this stratum (trials per event,
%occasion count, surface target, interval width). That this call is the
%seam's call is checked, not assumed: the coefficient draws it returns must
%equal the seam's reference records element for element, or the SEM cells
%of that row are unavailable ('sem_seam_mismatch').
%
%THE IDENTITY, AND WHY IT IS EXACT. Row 1 uses the result as it is and unit
%weights. Its numbers are not recomputed by this file's weighted formulas:
%for a row whose weights are all equal the mean and the endpoints are the
%seam's own pt, ll and ul (production's mean and quantile calls on the same
%vector), and for the SEMs the expression psyrat_gamma_difftrt_metrics uses
%(mean, and one quantile call with the pair of probabilities). Row 1 is
%therefore the main table, bit for bit, at any width and projection, where
%the main table prints the quantity. An alternative that EQUALS the fitted
%prior (the record's identical_to_fitted) is the same posterior. BY
%CONSTRUCTION it is given unit weights and the stored draws, whatever the
%record holds for it, and so reproduces row 1 exactly; this does not rest on
%two columns of the quadrature being equal bit for bit. A redraw would add
%Monte Carlo noise to a row that by definition cannot differ.
%
%--------------------------------------------------------------------------
%THE WEIGHTED REDUCTIONS
%--------------------------------------------------------------------------
%For a cell with per-draw values h(i) and weights w(i), wn = w/sum(w):
%  mean      sum(wn.*h)
%  SD        sqrt(sum(wn.*(h - mean).^2))
%  endpoint  the WEIGHTED QUANTILE at p = (1-CI)/2 and 1 - (1-CI)/2, defined
%            as follows. Drop draws of zero weight, sort the rest by h, and
%            give sorted draw k the plotting position
%               P(k) = wn(1) + ... + wn(k-1) + wn(k)/2,
%            the middle of the stretch of probability it owns. The quantile
%            is the piecewise linear function through the points
%            (P(k), h(k)), held at h(1) below P(1) and at h(n) above P(n).
%            WITH EQUAL WEIGHTS P(k) = (k - 0.5)/n, which is the definition
%            of MATLAB's quantile (its default, method 'exact' on a vector,
%            the "type 5" rule), so the two agree as functions. They need
%            not agree in the last bit, because the two interpolations are
%            written differently; that is why an equal-weight row takes
%            production's own numbers (above) and this formula serves only
%            rows whose weights differ.
%
%THE STANDARD ERROR OF A WEIGHTED MEAN (ratio estimator). The weighted mean
%is a ratio of two sample means, sum(w.*h)/sum(w). Its linearization is the
%mean of the influence values
%     I(i) = w(i)*(h(i) - mean)/mean(w),
%so its Monte Carlo standard error is that of the mean of I. It is computed
%by psyrat_mcmc_precision (field mcse_mean, the chain-aware estimate for the
%untransformed mean) on I in CHAIN ORDER, iterations by chains, obtained
%from the stored order with the stratum's verified draw index through
%psyrat_gamma_difftrt_chainorder, which is called once per table and
%returns the stored row of every iteration of every chain (instruction,
%section 3: "Preserve chain and draw order in all error estimates"). With
%unit weights I = h - mean and
%the standard error is that of the plain mean.
%THE k OF THE INFLUENCE VALUES is the right-tail generalized-Pareto shape of
%abs(I), from the same kernel with the gate's tail option (instruction,
%section 3: "Require estimated k below 0.5 for the absolute centered
%influence values used to certify the mean MCSE").
%THE ENDPOINT. With q a printed endpoint, the weighted fraction of draws at
%or below q, F = sum(wn.*(h <= q)), is again a ratio estimator, with
%influence values w.*((h <= q) - F)/mean(w) and standard error se_F from the
%same kernel in chain order. Its effective sample size is defined as
%     ESS = F*(1 - F)/se_F^2,
%the number of independent unweighted draws that would give the fraction the
%same standard error. With unit weights it equals the kernel's ess_at times
%(N - 1)/N.
%A CONSTANT ENDPOINT INDICATOR. When h <= q is the same (all 1 or all 0) for
%every draw of positive weight, F is set to that value exactly, and se_F and
%the ESS are unavailable (NaN), so the cell fails as
%'ess_endpoint_unavailable'. An indicator that does not vary carries no
%information about the precision of its endpoint. This happens at the upper
%endpoint when one draw holds at least 1 - CI of the normalized weight and
%has the largest value (at CI = 0.99, 1% of the weight, which the Kish
%screen allows at 8,000 draws): the weighted quantile is then that draw's
%value. Computing the ratio estimator anyway would subtract a sum of weights
%that rounds to 1 within a few units in the last place and could report an
%ESS near 1e15. For unit weights (the fitted row) it needs CI at or above
%1 - 1/N, and the fitted row is shown regardless.
%
%HOW GOOD THE STATED PRECISION IS, BY SIMULATION. From the unit 8b
%statistical review (reviews/UNIT08B_REVIEW_STATS.md of the release folder,
%finding m3 and attack 3): weights with a generalized-Pareto tail of shape
%0.3 and 0.5, a cell quantity independent of the weight or correlated with
%it, autocorrelated chains of 4 x 2,000 draws, 400 replicates per setting.
%These are simulations, not measurements on real results.
%  The mean. The stated standard error was 0.96 to 1.04 of the true Monte
%  Carlo SD at these shapes, except 0.72 to 0.76 at shape 0.5 with a quantity
%  correlated with the weight, where the influence-k rule blocked 91% to 96%
%  of the replicates. Among replicates that passed the cell rules, the mean
%  was covered at plus or minus two standard errors in 0.91 to 0.97.
%  The lower endpoint, BY AUTOCORRELATION OF THE CHAINS. Among replicates
%  that passed the cell rules, the stated endpoint effective sample size
%  EXCEEDED the true one, and the more so the stronger the autocorrelation.
%  At shape 0.3 with a quantity correlated with the weight (second pass of
%  the review, adjudication (b); three seeds of 400 replicates per value):
%      lag-1 autocorrelation   share passing   coverage of the lower endpoint   stated over true
%                              the cell rules  at plus or minus 2 stated SE     endpoint ESS (median)
%      0.80                    0.49            0.91                             1.5
%      0.85                    0.27            0.84                             1.9
%  (nominal coverage 0.95). At 0.5, one run of 400 gave 0.87, 0.95 and 1.3.
%  The review's first-pass files label their 0.85 runs "phi 0.8", a printing
%  error on the reviewer's side; the two sets of runs differ in the
%  autocorrelation and neither is wrong. At shape 0.5 with a quantity
%  independent of the weight the factor was 1.4 to 2.1 with coverage 0.92 to
%  0.94, and in one setting where 4% of the replicates passed (shape 0.5,
%  correlated, 16 replicates) the factor was 12 with coverage 0.13.
%  The upper endpoint was closer: factors of 0.9 to 1.7.
%So the endpoint effective sample size of a reweighted cell that passes is
%approximate, tends to be too high when the weights have a tail, and is LESS
%RELIABLE THE STRONGER THE AUTOCORRELATION of the chains. NO MARGIN IS
%APPLIED FOR THIS: the adopted texts set 1,000 and name no margin. Whether to
%add one is the owner's decision. No rule is changed here.
%
%--------------------------------------------------------------------------
%AVAILABILITY (specification, "Product-side availability")
%--------------------------------------------------------------------------
%ROW. From the record: the quadrature check, the Kish effective sample size
%and the weight k (see psyrat_gamma_difftrt_sensitivity). Here in addition:
%the seam must be ok for the copied result ('seam_not_ok:<category>') and
%chain order must be available ('chain_order_unavailable:<reason>'), because
%no standard error can be formed without it. A row that is unavailable for
%any of these has no cells.
%CELL, of an available row. All three must hold, each in the positive form:
%  c_mcse   the standard error of the mean within the tolerance of the
%           cell's class (specification, section 3.2):
%             bounded (G and D)    mcse <= P.gate.bounded.mcse_abs_max
%             positive (components and SEMs)
%                                  mcse <= tolerance * abs(mean), and
%                                  mcse <= tolerance * SD
%           both written as products, so nothing is divided.
%  c_ess_lower, c_ess_upper   the endpoint effective sample size at least
%           P.sensitivity.ess_endpoint_min at each endpoint.
%  c_khat   k of the influence values below P.sensitivity.influence_khat_max.
%READING, FOR THE OWNER. The cell paragraph of the specification applies the
%endpoint rule and the k rule to "a cell" without naming a class, and that is
%how they are applied here: to the six coefficients too. Section 3.2 gives
%the bounded class of the MAIN table neither rule. Applying the rules of
%section 3.2 class by class would print more coefficient cells.
%Reason codes of a cell: mcse_abs_high, mcse_rel_mean_high, mcse_rel_sd_high,
%mcse_unavailable, ess_endpoint_low, ess_endpoint_unavailable,
%influence_khat_high, influence_khat_unavailable, sem_seam_mismatch,
%quantity_unavailable (the seam returned no such record).
%An unavailable cell keeps its numbers in estimate and every diagnostic; its
%printed numbers are NaN and its text is
%'not estimable by reweighting (<reasons>)'. No row and no cell is dropped.
%
%THE FITTED ROW is the main table. Whether its numbers are certified is the
%gate's business, not this table's, and "not estimable by reweighting" would
%be false of it: its cells are always shown. Their diagnostics and the three
%rules are still computed and recorded, because for a direct refit under an
%alternative prior the fitted row of the refit's own table is the "refit
%side" of the comparison the validation makes (Ruling 2), where the influence
%values are the centered draws.
%
%RULING 2. The validation gates a cell only where k of the influence values
%is below P.sensitivity.validation_influence_khat_max on the reweighted and
%on the refit side, while the product prints cells up to
%P.sensitivity.influence_khat_max. khat_class records where each cell falls:
%'below_validation_bound', 'printed_not_gated', 'at_or_above_maximum' or
%'unavailable'. It is a record. It hides nothing: a cell is hidden by c_khat
%alone.
%
%COST of one call, in calls of the building blocks: one seam call for the
%fitted row and one per alternative that is available and not identical to
%the fitted prior (each is three summaries over every stratum at two grid
%nodes per axis, plus its probes); three surface-calculator calls per such
%row for the SEMs; and four calls of the precision kernel per cell (mean,
%tail, two endpoints), 60 per row. Not timed in MATLAB.
%MEMORY. The rows are computed one after the other, so the peak is one seam
%result (its header: about 66 MB at 8,000 draws for one stratum with two
%moderators and 150 participants of analysis 16, four times that at 32,000)
%plus the fifteen columns of one row (1 MB at 8,000 draws, 4 MB at 32,000).
%
%A KNOWN EDGE. The endpoint diagnostic needs every chain to have draws on
%both sides of the endpoint. With unit weights (the fitted row, or an
%alternative identical to the fitted prior) a chain that never crosses an
%endpoint makes the kernel return no standard error, and the cell is then
%'ess_endpoint_unavailable'. The fitted row is shown regardless; an identical
%alternative row would print the text for that cell although its numbers are
%the main table's. It needs very short chains or a chain that did not mix.
%
%Base MATLAB only. No random numbers. No state between calls.
%
% See also PSYRAT_GAMMA_DIFFTRT_SENSITIVITY, PSYRAT_GAMMA_DIFFTRT_REPORTED_DRAWS,
% PSYRAT_MCMC_PRECISION, PSYRAT_GAMMA_DIFFTRT_CHAINORDER, PSYRAT_GAMMA_DIFFTRT_POLICY.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 3; sel = []; end
if nargin < 4; rec = []; end
if nargin < 5; opts = []; end

T = struct('schema','psyrat_gamma_difftrt_sensitivity_table/1', ...
    'status','unavailable','complete',false,'reasons',{{}},'analysis','', ...
    'stratum',NaN,'selection',[],'quantities',[],'rows',[], ...
    'policy_version',NaN,'record_schema','','closure_hash_verified',false, ...
    'fitted_redraw_comparison_descriptive',[], ...
    'fit_qualification_present',false,'fit_qualification_as_stored',[]);
try
    T = local_table(T,REL,s,sel,rec,opts);
catch err
    %Anything unforeseen is a status, never an error.
    T.status = 'unavailable';
    T.reasons = [T.reasons, {['building_block_error:sensitivity_table:' local_id(err)]}];
end
T.complete = strcmp(T.status,'completed');
end

%=============================================================================
function T = local_table(T,REL,s,sel,rec,opts)
%---- 1. The result and the stratum ------------------------------------------
if ~local_is_gamma_difftrt(REL)
    T.status = 'not_applicable';
    T.reasons = {'not_gamma_difftrt'};
    return
end
T.analysis = REL.analysis;
nstrata = 0;
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && isfield(REL.out,'labels')
    nstrata = numel(REL.out.labels);
end
if nargin < 3 || ~(isnumeric(s) && isscalar(s) && isreal(s) && isfinite(s) && ...
        s >= 1 && s == round(s) && s <= nstrata)
    T.status = 'bad_selection';
    T.reasons = {sprintf('bad_selection:s must be one integer in 1..%d',nstrata)};
    return
end
T.stratum = s;

%The stored qualification of the fit, when the result has one: copied
%unchanged for a display. Read with isfield and never required. Nothing below
%reads these two fields.
if isfield(REL.out,'conv') && isstruct(REL.out.conv) && isscalar(REL.out.conv) && ...
        isfield(REL.out.conv,'gamma_difftrt_qualification')
    T.fit_qualification_present = true;
    T.fit_qualification_as_stored = REL.out.conv.gamma_difftrt_qualification;
end

%---- 2. Options and the policy ----------------------------------------------
return_draws = false;
override = false;
unbound = false;      %true only through the test seam unbound_record_for_test
P = [];
if ~isempty(opts)
    if ~isstruct(opts) || ~isscalar(opts) || ...
            ~all(ismember(fieldnames(opts),{'return_draws','policy','unbound_record_for_test'}))
        T.status = 'bad_selection';
        T.reasons = {['bad_selection:opts may hold return_draws, policy and ' ...
            'unbound_record_for_test only']};
        return
    end
    if isfield(opts,'return_draws')
        return_draws = isequal(opts.return_draws,true);
    end
    if isfield(opts,'policy') && ~isempty(opts.policy)
        P = opts.policy;
        override = true;
    end
    %TEST SEAM: skip the content check of the record (header, opts). Kept
    %apart from the policy seam on purpose: a test that only replaces the
    %policy must still have its record's contents checked.
    if isfield(opts,'unbound_record_for_test') && isequal(opts.unbound_record_for_test,true)
        unbound = true;
        override = true;
    end
end
if isempty(P)
    P = psyrat_gamma_difftrt_policy();
end
[numbers,missing] = psyrat_gamma_difftrt_sensitivity('policy_numbers',P);
if ischar(missing)        %the service call itself failed
    missing = {missing};
end
if ~isempty(missing)
    T.reasons = {['policy_incomplete:' strjoin(missing,',')]};
    return
end
if isfield(P,'version') && isnumeric(P.version) && isscalar(P.version)
    T.policy_version = double(P.version);
end
quantities = P.sensitivity.quantities;
T.quantities = rmfield(quantities,setdiff(fieldnames(quantities),{'name','class','reltype'}));

%---- 3. The priors of the seven rows, and the row skeleton ------------------
[priors,why] = psyrat_gamma_difftrt_sensitivity('prior_list',REL,P);
rows = [];
if isempty(why)
    rows = repmat(local_empty_row(),1,numel(priors));
    for j = 1:numel(priors)
        rows(j).label = priors(j).label;
        rows(j).prior = priors(j);
        rows(j).role = priors(j).role;
    end
else
    %Without the stored prior the rows cannot even be named after their
    %priors; they are still listed, by the policy's alternatives.
    alt = P.sensitivity.alternative_priors;
    rows = repmat(local_empty_row(),1,numel(alt) + 1);
    rows(1).label = 'fitted prior (not readable)';
    rows(1).role = 'fitted';
    for j = 1:numel(alt)
        rows(j+1).label = sprintf('%s, scale %g',char(string(alt(j).family)),alt(j).scale);
        rows(j+1).role = 'alternative';
    end
end
T.rows = rows;

%From here on the seven rows exist. Anything unforeseen below (a policy
%without a default selection, a damaged record, an error in a building block)
%leaves them listed, each unavailable with the reason: no row is dropped.
try
    T = local_fill(T,REL,s,sel,rec,P,numbers,priors,why,quantities,override,return_draws,unbound);
catch err
    reason = ['building_block_error:sensitivity_table:' local_id(err)];
    T.status = 'unavailable';
    T.reasons = {reason};
    T.rows = local_blank_rows(rows,reason,true);
end
end

%=============================================================================
function T = local_fill(T,REL,s,sel,rec,P,numbers,priors,why,quantities,override,return_draws,unbound)
%Steps 4 to 10: the selection, the record, and the rows.

%---- 4. The selection -------------------------------------------------------
selseam = struct('CI',P.default_selection.CI,'obs',P.default_selection.obs, ...
    'nocc',P.default_selection.nocc);
if ~isempty(sel)
    if ~isstruct(sel) || ~isscalar(sel)
        T.status = 'bad_selection';
        T.reasons = {'bad_selection:sel must be a scalar struct'};
        T.rows = local_blank_rows(T.rows,'bad_selection',true);
        return
    end
    extra = setdiff(fieldnames(sel),{'CI','obs','nocc','surface_target'});
    if ~isempty(extra)
        T.status = 'bad_selection';
        T.reasons = {['bad_selection:unknown field ' extra{1}]};
        T.rows = local_blank_rows(T.rows,'bad_selection',true);
        return
    end
    names = fieldnames(sel);
    for k = 1:numel(names)
        selseam.(names{k}) = sel.(names{k});
    end
end
%Two nodes per axis: the cheapest grid the gate admits; the reference profile
%and the variance table do not depend on it.
selseam.ngrid = 2;
selseam.reltype = 3;

%---- 5. The record ----------------------------------------------------------
if isempty(rec)
    if isfield(REL.out,'gamma_difftrt_sensitivity') && ...
            iscell(REL.out.gamma_difftrt_sensitivity) && ...
            numel(REL.out.gamma_difftrt_sensitivity) >= s
        rec = REL.out.gamma_difftrt_sensitivity{s};
    end
end
if isempty(rec)
    T.status = 'record_missing';
    T.reasons = {'record_missing'};
    T.rows = local_blank_rows(T.rows,'record_missing',true);
    return
end
need = {'schema','status','reasons','stratum','analysis','logw','theta','rows', ...
    'binding','versions','seed','fitted_prior','alternatives','identical_to_fitted', ...
    'policy_override','engine_override','ndraws', ...
    'fitted_redraw_comparison_descriptive'};
if ~isstruct(rec) || ~isscalar(rec) || ~all(isfield(rec,need)) || ...
        ~ischar(rec.schema) || ~ischar(rec.status)
    T.status = 'record_stale';
    T.reasons = {'record_stale:not a sensitivity record of this schema'};
    T.rows = local_blank_rows(T.rows,'record_stale',true);
    return
end
T.record_schema = rec.schema;
if ~strcmp(rec.schema,'psyrat_gamma_difftrt_sensitivity_record/1') || ...
        ~isequal(rec.stratum,s) || ~isequal(rec.analysis,REL.analysis)
    T.status = 'record_stale';
    T.reasons = {'record_stale:schema, stratum or analysis'};
    T.rows = local_blank_rows(T.rows,'record_stale',true);
    return
end
if strcmp(rec.status,'not_applicable')
    T.status = 'not_applicable';
    T.reasons = reshape(rec.reasons,1,[]);
    T.rows = local_blank_rows(T.rows,['not_applicable:' strjoin(T.reasons,',')],false);
    return
end
if ~strcmp(rec.status,'computed')
    T.status = 'unavailable';
    T.reasons = reshape(rec.reasons,1,[]);
    T.rows = local_blank_rows(T.rows,strjoin(T.reasons,','),true);
    return
end
if ~isempty(why)
    %The record exists but the stored prior can no longer be read.
    T.status = 'record_stale';
    T.reasons = {['record_stale:' why]};
    T.rows = local_blank_rows(T.rows,'record_stale',true);
    return
end

%---- 6. Does the record belong to this result, this policy, this engine? ----
stale = local_stale(rec,REL,s,P,numbers,priors,unbound);
if ~isempty(stale)
    T.status = 'record_stale';
    T.reasons = strcat('record_stale:',stale);
    T.rows = local_blank_rows(T.rows,'record_stale',true);
    return
end
%A non-empty summary digest that survived local_stale equals the installed one.
T.closure_hash_verified = isfield(rec,'summary_closure_hash') && ...
    ~isempty(rec.summary_closure_hash);
N = rec.ndraws;
J = numel(rec.alternatives);
%The record's descriptive comparison, copied unchanged. Not a verdict; not
%read by anything below.
T.fitted_redraw_comparison_descriptive = rec.fitted_redraw_comparison_descriptive;

%---- 7. Chain order for every series diagnosed below ------------------------
%Established ONCE, through the sanctioned route: the stored positions 1..N
%are put in chain order with the stratum's verified draw index, which also
%proves that the index belongs to these stored draws. order is iterations by
%chains and holds, for each iteration of each chain, the stored row of that
%draw; a series x in the stored order is then x(order) in chain order. (One
%call, not one per diagnostic: each call fingerprints the stored draws.)
index = REL.out.draw_index{s};
binding = struct('stratum',s);
binding.order_source = REL.out.b{s};
[order,chain_ok,chain_why] = psyrat_gamma_difftrt_chainorder((1:N)',index,binding);
if ~chain_ok || numel(order) ~= N
    chain_ok = false;
    order = [];
    if isempty(chain_why); chain_why = 'order_length_mismatch'; end
end

%---- 8. The fitted row: the result as it is, unit weights -------------------
ci = selseam.CI;
[V0,why0] = local_row_values(REL,s,selseam,quantities);
if ~isempty(why0)
    T.status = 'unavailable';
    T.reasons = {why0};
    T.rows = local_blank_rows(T.rows,why0,true);
    return
end
T.selection = struct('CI',V0.ci,'obs_ev',V0.obs_ev,'nocc',V0.nocc, ...
    'surface_target',V0.surface_target);
ci = V0.ci;
unit = ones(N,1);
row = T.rows(1);
row.available = true;
row.identical_to_fitted = true;
row.kish_ess = N; row.kish_fraction = 1; row.weights_constant = true;
row.mean_weight = 1;
row.c_quadrature = true; row.c_kish = true; row.c_weight_khat = true;
row.cells = local_cells(V0,unit,ci,quantities,P,numbers,order,chain_ok, ...
    true,return_draws);
if ~chain_ok
    row.reasons = {['chain_order_unavailable:' chain_why]};   %diagnostics only
end
T.rows(1) = row;

%---- 9. The six alternatives -------------------------------------------------
for j = 1:J
    row = T.rows(j+1);
    rr = rec.rows(j);
    row.identical_to_fitted = isequal(rec.identical_to_fitted(j),true);
    row.kish_ess = rr.kish_ess; row.kish_fraction = rr.kish_fraction;
    row.weight_khat = rr.weight_khat; row.weights_constant = rr.weights_constant;
    row.mean_weight = rr.mean_weight;
    row.c_quadrature = rr.c_quadrature; row.c_kish = rr.c_kish;
    row.c_weight_khat = rr.c_weight_khat;
    reasons = reshape(rr.reasons,1,[]);
    usable = isequal(rr.available,true) && isempty(reasons);
    if ~chain_ok
        reasons{end+1} = ['chain_order_unavailable:' chain_why]; %#ok<AGROW>
        usable = false;
    end
    cells = [];
    if usable
        try
            if row.identical_to_fitted
                %The same posterior: unit weights and the stored draws, by
                %construction (header, "THE IDENTITY").
                w = unit;
                Vj = V0;
            else
                lw = rec.logw(:,j);
                w = exp(lw - max(lw));
                Rj = local_replace(REL,s,rec.theta(:,1:2,j),rec.theta(:,3,j));
                [Vj,whyj] = local_row_values(Rj,s,selseam,quantities);
                if ~isempty(whyj)
                    reasons{end+1} = whyj; %#ok<AGROW>
                    usable = false;
                end
            end
            if usable
                cells = local_cells(Vj,w,ci,quantities,P,numbers,order, ...
                    true,false,return_draws);
            end
        catch err
            reasons{end+1} = ['building_block_error:row:' local_id(err)]; %#ok<AGROW>
            usable = false;
            cells = [];
        end
    end
    row.available = usable;
    row.reasons = reasons;
    row.cells = cells;
    if ~usable
        row.text = local_text(reasons);
    end
    T.rows(j+1) = row;
end

%---- 10. Status --------------------------------------------------------------
if override || isequal(rec.policy_override,true) || isequal(rec.engine_override,true)
    T.status = 'test_override';
    T.reasons = {'test_override'};
else
    T.status = 'completed';
end
end

%=============================================================================
function stale = local_stale(rec,REL,s,P,numbers,priors,unbound)
%Names of what no longer matches between the record and the result, the
%policy or the engine, or between the record and its own content digest.
%Empty when the record may be used. unbound (test seam only) skips the
%content check.
stale = {};
[b,why] = psyrat_gamma_difftrt_sensitivity('binding',REL,s);
if ~isempty(why) || ~isstruct(rec.binding)
    stale{end+1} = 'binding_unavailable';
else
    names = fieldnames(b);
    for k = 1:numel(names)
        if ~isfield(rec.binding,names{k}) || ~isequal(rec.binding.(names{k}),b.(names{k}))
            stale{end+1} = ['stored_' names{k}]; %#ok<AGROW>
        end
    end
end
%the fitted prior and the alternatives, as stored now and as the policy lists
same = isstruct(rec.fitted_prior) && isscalar(rec.fitted_prior) && ...
    numel(rec.alternatives) == numel(priors) - 1;
if same
    recp = [rec.fitted_prior, reshape(rec.alternatives,1,[])];
    for j = 1:numel(priors)
        for f = {'family','scale','tail_scale','lkj'}
            if ~isfield(recp,f{1}) || ~isequal(recp(j).(f{1}),priors(j).(f{1}))
                same = false;
            end
        end
    end
end
if ~same
    stale{end+1} = 'priors';
end
%the summary-side code the record was made under (unit 9). An empty digest
%means "not certified" (a record made before unit 9, or a fit-time summary
%certificate that could not be completed): not stale for that, but never
%reported as verified either. A digest that differs from the installed
%summary certificate is stale.
if isfield(rec,'summary_closure_hash') && ~isempty(rec.summary_closure_hash)
    try
        installed = psyrat_gamma_difftrt_certificate('summary');
        if ~strcmp(installed.status,'complete') || ...
                ~strcmp(installed.digest,rec.summary_closure_hash)
            stale{end+1} = 'summary_closure';
        end
    catch
        stale{end+1} = 'summary_closure';
    end
end
%the seed the uniforms were made from
if ~isstruct(rec.seed) || ~isfield(rec.seed,'stored_seed') || ~isfield(REL,'seed') || ...
        ~isequal(rec.seed.stored_seed,double(REL.seed))
    stale{end+1} = 'seed';
end
%the policy: its version and every number this unit reads
v = rec.versions;
if ~isstruct(v) || ~isfield(v,'policy_version') || ~isfield(v,'policy_numbers') || ...
        ~isfield(P,'version') || ~isequal(v.policy_version,double(P.version)) || ...
        ~isequal(v.policy_numbers,numbers)
    stale{end+1} = 'policy';
end
%the engine: the numerical settings the record was made with must be the
%engine's settings today, at the policy's two tolerances. (A record made
%through the engine test seam is not stale for that; it is a test override.)
if ~isequal(rec.engine_override,true)
    try
        now = psyrat_gamma_difftrt_occ_marginal('defaults');
        now.tol_shell = numbers.quadrature_shell_max;
        now.tol_logm = numbers.quadrature_logweight_change_max;
        if ~isstruct(rec.quad) || ~isfield(rec.quad,'engine_options') || ...
                ~isequal(rec.quad.engine_options,now)
            stale{end+1} = 'engine_options';
        end
    catch
        stale{end+1} = 'engine_options';
    end
end
%shapes
if ~isnumeric(rec.ndraws) || ~isscalar(rec.ndraws) || ...
        ~isequal(size(rec.logw),[rec.ndraws numel(priors)-1]) || ...
        ~isequal(size(rec.theta),[rec.ndraws 3 numel(priors)-1]) || ...
        numel(rec.rows) ~= numel(priors) - 1
    stale{end+1} = 'shape';
end
%the record's own contents. The checks above bind the record to the result,
%the policy and the engine, but they read only the SHAPES of the redraws and
%the log weights, and the row screens are reused from the record without
%being recomputed. The record therefore carries, from the moment it was
%made, a digest of exactly the fields that decide the table's numbers
%(psyrat_gamma_difftrt_sensitivity, 'content_digest'): theta, logw, rows and
%identical_to_fitted. A record whose digest is absent (made by code before
%the digest existed) or differs (changed after it was made) is stale. Fields
%that are written later on purpose (summary_closure_hash and its note, by
%psyrat_gamma_difftrt_finalize) are outside the digest. TRUST MODEL: like the
%bindings above, this detects accidental change (a damaged file, a partial
%merge, a record edited in a test or by hand), not a deliberate edit, since
%whoever edits the record can also recompute its digest.
%COST: one SHA-256 over 24 doubles per draw (theta and logw) plus six small
%row structs: about 1.5 MB at 8,000 draws and 6 MB at 32,000. Estimated
%from the serializer's code (not timed), tens of milliseconds per call,
%small beside the seam calls this table makes for every row.
if ~isequal(unbound,true)
    [d,dwhy] = psyrat_gamma_difftrt_sensitivity('content_digest',rec);
    if ~isfield(rec,'content_digest') || ~ischar(rec.content_digest) || ...
            isempty(rec.content_digest) || ~isempty(dwhy) || ~ischar(d) || ...
            ~strcmp(d,rec.content_digest)
        stale{end+1} = 'content';
    end
end
end

%=============================================================================
function R = local_replace(REL,s,sd_occ,cor_o)
%The result with the stored occasion SDs and correlation of stratum s
%replaced, in the stored draw order and in the stored container form (the
%summary reads these fields with cell2mat, so a field stored as num2cell
%stays num2cell). REL itself is not changed.
%THE COPY CARRIES NO CERTIFICATE (unit 9). It holds replaced posterior
%fields, which the fit certificate does not bind (only b is bound; see
%psyrat_gamma_difftrt_qualification, WHAT THE BINDING PROTECTS AGAINST). It
%reaches the label resolver only through psyrat_dynrel_summary, called by
%the seam in local_row_values; without out.gamma_difftrt_certificate the
%resolver gives Development-only at once ('fit_certificate_missing', no
%hashing), and the label is discarded there anyway. No number depends on the
%certificate record. The copy is local to local_fill: it is never returned,
%stored in T, or saved.
R = REL;
if isfield(R.out,'gamma_difftrt_certificate')
    R.out = rmfield(R.out,'gamma_difftrt_certificate');
end
if iscell(R.out.sd_occ{s})
    R.out.sd_occ{s} = num2cell(sd_occ);
else
    R.out.sd_occ{s} = sd_occ;
end
if iscell(R.out.cor_o{s})
    R.out.cor_o{s} = num2cell(cor_o);
else
    R.out.cor_o{s} = cor_o;
end
end

%=============================================================================
function [V,why] = local_row_values(R,s,selseam,quantities)
%Per-draw values of the fifteen quantities for the result R (the fitted
%result, or a copy with the redraw), through the production seam.
% V.h         N-by-15, stored draw order (NaN column where unavailable)
% V.prod      15-by-3: production's own [mean lower upper] of each column
% V.reason    1-by-15 cellstr: '' or why the column is unavailable
% V.ci, V.obs_ev, V.nocc, V.surface_target   the settings the seam resolved
V = struct();
why = '';
Q = psyrat_gamma_difftrt_reported_draws(R,s,selseam);
if ~isscalar(Q) || ~isequal(Q.seam_ok,true)
    category = 'unknown';
    if isscalar(Q) && iscell(Q.reasons) && ~isempty(Q.reasons)
        category = strtok(Q.reasons{1},':');
    end
    why = ['seam_not_ok:' category];
    return
end
N = Q.ndraws;
nq = numel(quantities);
V.h = NaN(N,nq);
V.prod = NaN(nq,3);
V.reason = repmat({''},1,nq);
V.ci = Q.ci; V.obs_ev = Q.obs_ev; V.nocc = Q.nocc; V.surface_target = Q.surface_target;
names = {Q.quantities.name};

%(a) Quantities the seam returns under the name the policy lists.
for c = 1:nq
    g = quantities(c).gated_name;
    if isempty(g); continue; end
    k = find(strcmp(names,g));
    if numel(k) ~= 1 || numel(Q.quantities(k).draws) ~= N
        V.reason{c} = 'quantity_unavailable';
        continue
    end
    V.h(:,c) = Q.quantities(k).draws(:);
    V.prod(c,:) = [Q.quantities(k).pt Q.quantities(k).ll Q.quantities(k).ul];
end

%(b) The SEMs: a direct call of the surface calculator at the reference
%profile, tied to the seam by exact equality of the coefficient draws.
tags = {'CE','CS','CES'};
k0 = find(strcmp(names,'surface.CE.reference.G'));
ndim = 0;
if numel(k0) == 1
    ndim = numel(Q.quantities(k0).z);       %0 or [0 0]
end
edge = (1 - Q.ci)/2;
for kind = 1:3
    cg = local_find_sem(quantities,'SEMg',kind);
    cd = local_find_sem(quantities,'SEMd',kind);
    if isempty(cg) && isempty(cd); continue; end
    ok = false;
    msg = 'sem_seam_mismatch';
    try
        if ~(ndim == 1 || ndim == 2)
            error('sens:ndim','The number of moderators could not be read.');
        end
        A = local_stratum_draws(R,s);
        args = {'b',A.b,'b_sigma',A.bsig,'b_dim',A.bdim,'b_sigma_dim',A.bsigdim, ...
            'sd_id',A.sdid,'cor_id',A.corid,'sd_trl',A.sdtrl,'sd_occ',A.sdocc, ...
            'sd_tid',A.sdtid,'sd_oid',A.sdoid,'sd_to',A.sdto, ...
            'cor_t',A.cort,'cor_o',A.coro,'cor_pt',A.corpt,'cor_po',A.corpo, ...
            'cor_ot',A.corot,'ndim',ndim,'nocc',Q.nocc,'CI',Q.ci, ...
            'reltype',kind,'obs',Q.obs_ev,'surface_target',Q.surface_target};
        if ndim == 1
            [~,d] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:},'z1',0);
        else
            [~,d] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:},'z1',0,'z2',0);
        end
        kg = find(strcmp(names,['surface.' tags{kind} '.reference.G']));
        kd = find(strcmp(names,['surface.' tags{kind} '.reference.D']));
        ok = numel(kg) == 1 && numel(kd) == 1 && ...
            isequal(d.G.coeff(:,1,1),Q.quantities(kg).draws(:)) && ...
            isequal(d.D.coeff(:,1,1),Q.quantities(kd).draws(:));
    catch err
        msg = ['building_block_error:surface_calculator:' local_id(err)];
    end
    for pair = {cg,'G'; cd,'D'}'
        c = pair{1};
        if isempty(c); continue; end
        if ~ok
            V.reason{c} = msg;
            continue
        end
        x = d.(pair{2}).sem(:,1,1);
        V.h(:,c) = x;
        %The expression of psyrat_gamma_difftrt_metrics (localSummary): the
        %mean, and ONE quantile call with the pair of probabilities.
        interval = quantile(x,[edge 1-edge]);
        V.prod(c,:) = [mean(x) interval(1) interval(2)];
    end
end
%Anything else the policy lists and neither route serves.
for c = 1:nq
    if isempty(quantities(c).gated_name) && isempty(V.reason{c}) && all(isnan(V.h(:,c)))
        V.reason{c} = 'quantity_unavailable';
    end
end
end

function c = local_find_sem(quantities,prefix,kind)
%Index of the policy quantity named '<prefix>.<tag>' with reltype kind
%('SEMg' is the relative-error SEM paired with G, 'SEMd' the absolute-error
%SEM paired with D), or [].
c = [];
for k = 1:numel(quantities)
    nm = quantities(k).name;
    if ischar(nm) && strncmp(nm,[prefix '.'],numel(prefix) + 1) && ...
            isequal(quantities(k).reltype,kind) && isempty(quantities(k).gated_name)
        c = k;
        return
    end
end
end

function A = local_stratum_draws(REL,s)
%The draw arrays of stratum s, read exactly as psyrat_dynrel_summary and the
%per-draw seam read them (psyrat_gamma_difftrt_reported_draws,
%local_stratum_draws; the two must stay identical).
A.b = cell2mat(REL.out.b{s});
A.bsig = cell2mat(REL.out.b_sigma{s});
A.bdim = cell2mat(REL.out.b_dim{s});
A.bsigdim = cell2mat(REL.out.b_sigma_dim{s});
A.sdid = cell2mat(REL.out.sd_id{s});
A.corid = cell2mat(REL.out.cor_id{s});
A.sdtrl = cell2mat(REL.out.sd_trl{s}); A.sdocc = cell2mat(REL.out.sd_occ{s});
A.sdtid = cell2mat(REL.out.sd_tid{s}); A.sdoid = cell2mat(REL.out.sd_oid{s});
A.sdto = cell2mat(REL.out.sd_to{s});
A.cort = cell2mat(REL.out.cor_t{s}); A.coro = cell2mat(REL.out.cor_o{s});
A.corpt = cell2mat(REL.out.cor_pt{s}); A.corpo = cell2mat(REL.out.cor_po{s});
A.corot = cell2mat(REL.out.cor_ot{s});
end

%=============================================================================
function cells = local_cells(V,w,ci,quantities,P,numbers,order,chain_ok, ...
    always_shown,return_draws)
%The fifteen cells of one row. w is N-by-1 in the stored draw order, scaled
%arbitrarily. order is the iterations-by-chains matrix of stored rows (step 7
%of local_fill). always_shown is true for the fitted row (header, "THE FITTED
%ROW").
nq = numel(quantities);
cells = repmat(local_empty_cell(),1,nq);
equal_weights = max(w) == min(w);
wn = w/sum(w);
wbar = mean(w);
edge = (1 - ci)/2;
tail = P.gate.positive.khat_tail;
for c = 1:nq
    cell_ = local_empty_cell();
    cell_.name = quantities(c).name;
    cell_.class = quantities(c).class;
    reasons = {};
    h = V.h(:,c);
    if ~isempty(V.reason{c}) || any(~isfinite(h))
        if isempty(V.reason{c})
            reasons = {'quantity_unavailable:nonfinite'};
        else
            reasons = V.reason(c);
        end
        cell_.reasons = reasons;
        cell_.text = local_text(reasons);
        cells(c) = cell_;
        continue
    end

    %---- the three printed numbers
    if equal_weights
        est = V.prod(c,:);                     %production's own numbers
    else
        est = [sum(wn.*h), local_wquantile(h,wn,edge), local_wquantile(h,wn,1-edge)];
    end
    m = est(1);
    cell_.estimate = est;
    cell_.sd = sqrt(sum(wn.*(h - m).^2));

    %---- diagnostics, on series in chain order
    if chain_ok
        infl = w.*(h - m)/wbar;                %influence values of the mean
        dm = local_kernel(infl,order,'none');
        cell_.mcse = dm.mcse_mean;
        da = local_kernel(abs(infl),order,tail);
        cell_.khat_influence = da.khat;
        for e = 1:2
            below = double(h <= est(1+e));
            %A CONSTANT INDICATOR among the draws that carry weight has no
            %variation to measure, so its fraction is exactly 0 or 1 and its
            %effective sample size is UNAVAILABLE (header, "A CONSTANT
            %ENDPOINT INDICATOR"). It happens at the UPPER endpoint when one
            %draw holds at least 1 - CI of the normalized weight and has the
            %largest value of the cell: the weighted quantile is then that
            %draw's value and every weighted draw is at or below it. Without
            %this branch F = sum(wn) rounds to 1 minus or plus a few units in
            %the last place, the series below - F is that residue times the
            %weights, and the reported ESS can be near 1e15, which passes the
            %endpoint rule for an endpoint that is a single draw. (The LOWER
            %endpoint cannot reach this branch for a cell that varies: the
            %draw that holds the smallest value is always at or below it.)
            bc = below(w > 0);
            if ~isempty(bc) && all(bc == bc(1))
                F = bc(1);
                se = NaN;
                ess = NaN;
            else
                F = sum(wn.*below);
                de = local_kernel(w.*(below - F)/wbar,order,'none');
                se = de.mcse_mean;
                ess = NaN;
                if isfinite(se) && se > 0
                    ess = F*(1 - F)/se^2;
                end
            end
            if e == 1
                cell_.fraction_lower = F; cell_.se_fraction_lower = se; cell_.ess_lower = ess;
            else
                cell_.fraction_upper = F; cell_.se_fraction_upper = se; cell_.ess_upper = ess;
            end
        end
    end

    %---- the three rules, each in the positive form
    mcse = cell_.mcse;
    switch cell_.class
        case 'bounded'
            cell_.c_mcse = isfinite(mcse) && mcse <= numbers.bounded_mcse_abs_max;
            if ~isfinite(mcse)
                reasons{end+1} = 'mcse_unavailable'; %#ok<AGROW>
            elseif ~cell_.c_mcse
                reasons{end+1} = 'mcse_abs_high'; %#ok<AGROW>
            end
        case 'positive'
            ok_mean = isfinite(mcse) && mcse <= numbers.positive_mcse_rel_mean_max*abs(m);
            ok_sd = isfinite(mcse) && isfinite(cell_.sd) && ...
                mcse <= numbers.positive_mcse_rel_sd_max*cell_.sd;
            cell_.c_mcse = ok_mean && ok_sd;
            if ~isfinite(mcse)
                reasons{end+1} = 'mcse_unavailable'; %#ok<AGROW>
            else
                if ~ok_mean; reasons{end+1} = 'mcse_rel_mean_high'; end %#ok<AGROW>
                if ~ok_sd;   reasons{end+1} = 'mcse_rel_sd_high'; end %#ok<AGROW>
            end
        otherwise
            %A class this unit has no tolerance for can never pass.
            cell_.c_mcse = false;
            reasons{end+1} = 'class_unknown'; %#ok<AGROW>
    end
    cell_.c_ess_lower = isfinite(cell_.ess_lower) && cell_.ess_lower >= numbers.ess_endpoint_min;
    cell_.c_ess_upper = isfinite(cell_.ess_upper) && cell_.ess_upper >= numbers.ess_endpoint_min;
    if ~isfinite(cell_.ess_lower) || ~isfinite(cell_.ess_upper)
        reasons{end+1} = 'ess_endpoint_unavailable'; %#ok<AGROW>
    elseif ~(cell_.c_ess_lower && cell_.c_ess_upper)
        reasons{end+1} = 'ess_endpoint_low'; %#ok<AGROW>
    end
    k = cell_.khat_influence;
    cell_.c_khat = isfinite(k) && k < numbers.influence_khat_max;
    if ~isfinite(k)
        reasons{end+1} = 'influence_khat_unavailable'; %#ok<AGROW>
        cell_.khat_class = 'unavailable';
    elseif ~cell_.c_khat
        reasons{end+1} = 'influence_khat_high'; %#ok<AGROW>
        cell_.khat_class = 'at_or_above_maximum';
    elseif k < numbers.validation_influence_khat_max
        cell_.khat_class = 'below_validation_bound';
    else
        cell_.khat_class = 'printed_not_gated';
    end

    cell_.reasons = reasons;
    cell_.available = always_shown || isempty(reasons);
    if cell_.available
        cell_.printed = est;
    else
        cell_.text = local_text(reasons);
    end
    if return_draws
        cell_.draws = h;
        cell_.weights = wn;
    end
    cells(c) = cell_;
end
end

function d = local_kernel(x,order,tail)
%psyrat_mcmc_precision on a series given in the stored draw order, after it
%is put in chain order: x(order) is iterations by chains (step 7 of
%local_fill). Any failure gives NaN outputs.
d = struct('mcse_mean',NaN,'khat',NaN);
try
    if numel(x) == numel(order) && ~isempty(order)
        r = psyrat_mcmc_precision(x(order),'tail',tail);
        d.mcse_mean = r.mcse_mean;
        d.khat = r.khat;
    end
catch
    %left unavailable
end
end

function q = local_wquantile(h,wn,p)
%Weighted quantile at probability p (header, "THE WEIGHTED REDUCTIONS").
keep = wn > 0;
h = h(keep);
wn = wn(keep);
[h,order] = sort(h);
wn = wn(order)/sum(wn);
pos = cumsum(wn) - wn/2;          %plotting position of each sorted draw
n = numel(h);
if n == 0
    q = NaN;
elseif p <= pos(1)
    q = h(1);
elseif p >= pos(n)
    q = h(n);
else
    k = find(pos <= p,1,'last');  %pos is strictly increasing: weights are positive
    q = h(k) + (p - pos(k))/(pos(k+1) - pos(k))*(h(k+1) - h(k));
end
end

%=============================================================================
function rows = local_blank_rows(rows,reason,as_reweighting)
%Every row unavailable for one table-level reason. No row is dropped.
for j = 1:numel(rows)
    rows(j).available = false;
    rows(j).reasons = {reason};
    if as_reweighting
        rows(j).text = local_text({reason});
    else
        rows(j).text = ['not applicable (' reason ')'];
    end
    rows(j).cells = [];
end
end

function text = local_text(reasons)
%The text an unavailable row or cell prints (specification, "Product-side
%availability": 'prints "not estimable by reweighting" with its reason').
text = ['not estimable by reweighting (' strjoin(reshape(reasons,1,[]),', ') ')'];
end

function row = local_empty_row()
row = struct('label','','role','','prior',[],'identical_to_fitted',false, ...
    'available',false,'reasons',{{}},'text','','kish_ess',NaN,'kish_fraction',NaN, ...
    'weight_khat',NaN,'weights_constant',false,'mean_weight',NaN, ...
    'c_quadrature',false,'c_kish',false,'c_weight_khat',false,'cells',[]);
end

function c = local_empty_cell()
c = struct('name','','class','','estimate',[NaN NaN NaN],'printed',[NaN NaN NaN], ...
    'available',false,'reasons',{{}},'text','','sd',NaN,'mcse',NaN, ...
    'ess_lower',NaN,'ess_upper',NaN,'fraction_lower',NaN,'fraction_upper',NaN, ...
    'se_fraction_lower',NaN,'se_fraction_upper',NaN,'khat_influence',NaN, ...
    'khat_class','unavailable','c_mcse',false,'c_ess_lower',false, ...
    'c_ess_upper',false,'c_khat',false,'draws',[],'weights',[]);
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
