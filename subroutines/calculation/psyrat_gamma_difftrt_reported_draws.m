function Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel)
%PSYRAT_GAMMA_DIFFTRT_REPORTED_DRAWS Per-draw values behind the reported numbers
%of the Gamma two-facet dynamic difference analyses 15/16, with a self-check.
%
% Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel)
%
%WHAT THIS IS FOR. The draw-derived numbers the toolbox reports for analyses
%15/16 (the generalizability and dependability coefficients and the ICCs of the
%surface, the variance-component rows, and the analysis-16 participant values)
%are posterior means, most with an equal-tailed interval, each reduced from a
%vector of posterior draws. Not every reported number is of that kind: trial
%and occasion counts and the moderator axes are not draw-derived, and the report
%prints the surface ICCs as point estimates without their intervals. A
%convergence and precision gate has to assess the Monte Carlo precision of the
%draw-derived numbers, so it needs the draw vectors. This function collects
%them, one record per quantity, through the per-draw outputs of the calculators
%and the 'return_draws' option of psyrat_dynrel_summary.
%
%WHAT THE SELF-CHECK ESTABLISHES, AND WHAT IT DOES NOT.
% (1) Agreement of the reductions. For every quantity whose number the summary
%     stores, the mean and interval of the returned draws, computed with the
%     expression the summary uses, must equal the stored number exactly
%     (isequal). This shows that the returned vector reduces to the stored
%     number. It does NOT show that the vector is in the stored draw order: a
%     mean and quantiles are blind to a permutation.
% (2) Draw order, at three probes. For every quantity, the value at the first
%     draw, at one fixed interior draw (ceil(n/2)) and at the last draw is
%     recomputed from that draw alone, through the same calculator (the
%     surface calculator for surface quantities; a one-draw summary for the
%     variance table and the participant table), and must equal the element of
%     the returned vector at that position.
%     WHAT IT CATCHES AND WHAT IT CANNOT. It catches a vector that is
%     misaligned, rotated, sorted or reversed, whenever that moves a draw into
%     one of the three probed positions. It cannot detect any permutation that
%     leaves the first, middle and last positions in place. A chain-major
%     versus draw-major reshape always keeps the first and last draws where
%     they are; it is caught by the middle probe when there are two or more
%     chains (8,000 draws in 4 chains moves index 3999 to 7997, for example),
%     not otherwise. A reversal is not caught when the first and last draws are
%     equal and the middle probe is the fixed point of the reversal (odd n).
%     THE COMPARISON RULE, one rule for every probe:
%        abs(a - b) <= tol * max(abs(a),abs(b)) + realmin
%     It does not require bit-identity, because MATLAB does not document that
%     exp, expm1, log1p, sqrt or a row reduction (sum(...,2)) return the same
%     bits for a one-row array as for an 8,000-row one. tol is 1e-12 (about
%     4,500 eps) for values computed draw by draw without a matrix product
%     (one moderator, and every variance-table row, evaluated at z = 0): a
%     last-place difference in a transcendental function is multiplied by its
%     condition number (|x| for exp(x), with |x| of order 10 to 50 on the
%     observed-score scale) and by the few such steps in a chain, which stays
%     orders below 1e-12. tol is 1e-9 for surface and participant values with
%     two moderators, where the log-scale surface is a matrix-vector product
%     (draws x 3 times 3 x 1) that BLAS may round differently for one row than
%     for many, and where the stable contrast can difference two nearly equal
%     event values, which amplifies a last-place change in its inputs by the
%     ratio of the event value to the difference. A genuine reordering moves a
%     value by the scale of the posterior SD, which in any real fit exceeds
%     these tolerances by many orders of magnitude, so nothing is lost; two
%     draws closer than the tolerance are interchangeable for the gate.
% Any failure makes seam_ok false, and the gate must then treat the precision
% of the run as unavailable.
%
%Inputs
% REL - a result of analysis 15 (ic_diff_dynrel_trt) or 16
%       (ic_diff_dynrel_sserrvar_trt) with family 'gamma' and gammascale 2.
%       Any other result returns seam_ok = false with reason 'not_gamma_difftrt'.
% s   - the strata: a scalar index, a vector of indices, or 'all'. Q has one
%       element per requested stratum, in the requested order; a scalar s
%       returns one element, as before.
% sel - struct of the summary settings; every field is optional and takes the
%       psyrat_dynrel_summary default when absent:
%         CI (.95), ngrid (25), obs ([]), nocc ([]), reltype (3),
%         surface_target ([]).
%       A field outside this list is refused (reason 'unknown_sel_field:<f>'),
%       so a misspelled setting cannot fall back to a default silently.
%       sel.fault is a TEST SEAM and nothing else. Its values ('swap_stratum',
%       'swap_corner', 'drop_row_draws', 'truncate_draws', 'unknown_symbol',
%       'permute_draws', 'late_error') each corrupt one step so that a test
%       can show the matching self-check fires ('late_error' drops the draws
%       of table row 1, then raises an error after the table, to show that
%       the earlier records and reasons survive). Any non-empty value also adds the reason
%       'fault_injected:<value>', so a call that sets it can never return
%       seam_ok = true.
%
%What is read from the summary rather than re-derived. The grid axes (z1, z2),
%the per-event trial counts (obs_ev), the occasion count (nocc), the resolved
%surface target and the interval width are all taken from the summary's own
%output for each stratum, so the draws are formed at exactly the settings the
%stored numbers were formed at. The draw arrays are read from REL.out exactly
%as the summary reads them (cell2mat of each stratum's cell).
%
%FAILS CLOSED. The three coefficient-type summaries (CE, CS, CES) are computed
%once and shared by every requested stratum. If any one of them errors, every
%requested stratum returns seam_ok = false, even though the summary at the
%selected coefficient type might exist on its own. An error confined to one
%stratum's calculator calls fails that stratum only. The function itself does
%not throw for a well-formed 15/16 result: errors become reasons.
%
%Output: struct array Q, one element per requested stratum (1x1 on an early
%refusal such as a foreign design or an invalid stratum specification).
% Q.seam_ok     - true only when every check passed.
% Q.reasons     - cellstr; empty when seam_ok is true. Each entry is
%                 '<category>:<detail>'. Categories: not_gamma_difftrt,
%                 bad_sel, unknown_sel_field, bad_reltype, unknown_fault,
%                 fault_injected, bad_stratum_index, calculator_error,
%                 draw_order_check_error, summaries_disagree,
%                 varcomp_depends_on_reltype, varcomp_draws_missing,
%                 varcomp_draws_count_mismatch, table_row_without_draws,
%                 unknown_symbol, ambiguous_symbol, comparator_missing,
%                 participant_count_mismatch, participant_schema_mismatch,
%                 draws_length_mismatch, printed_mismatch,
%                 draw_order_mismatch, reference_calculator_mismatch,
%                 reference_grid_dependence, duplicate_name.
% Q.ci          - the interval width the reductions use (the summary's ci).
% Q.analysis, Q.stratum, Q.ndraws, Q.surface_target, Q.obs_ev, Q.nocc,
% Q.z1, Q.z2    - the settings the quantities belong to.
% Q.quantities  - struct array, one element per quantity:
%   name        - stable, unique, machine-readable name (scheme below).
%   label       - the label the quantity is printed under.
%   class       - 'bounded', 'positive' or 'signed'; see CLASSES.
%   profile     - 'reference', 'corner_<a>' (one moderator) or
%                 'corner_<a><c>' (two moderators), 'table', or
%                 'participant:<id>'.
%   reltype     - 1 (CE), 2 (CS) or 3 (CES); NaN for a quantity that does not
%                 depend on the coefficient type (table rows, residual SD).
%   z           - the moderator values of a surface quantity ([] otherwise).
%   draws       - the draws-by-1 column the number is reduced from, in the
%                 stored draw order.
%   pt, ll, ul  - its mean and equal-tailed interval, computed with exactly the
%                 expression the summary uses for that quantity.
%   printed     - [pt ll ul] as stored in the summary; NaN where the summary
%                 stores no such number.
%   has_printed - logical 1x3, true where printed holds a stored number. It
%                 separates "no comparator" from a stored NaN.
%   has_stored_comparator - logical scalar, any(has_printed): the summary
%                 stores a number for this quantity, so check (1) applies.
%                 False for the reference profile unless zero is a grid node.
%
%NAMES
%   surface.<CE|CS|CES>.<profile>.<G|D|ICCg|ICCd>   group surface
%   surface.<profile>.sige                          residual contrast SD
%   varcomp.<symbol>                                variance-table row
%   participant.<id>.<G|D|ICCg|ICCd|SEMg|SEMd>      analysis 16 table row
%G is the generalizability coefficient (relative error) and D the
%dependability coefficient (absolute error). ICCg/ICCd are the
%single-observation relative/absolute ICCs, and SEMg/SEMd the relative-error and
%absolute-error SEMs (printed as sem_gen and sem_dep).
%
%COVERAGE, per stratum
% (i)  The group surface at the corners of the moderator grid (first and last
%      node of each axis; a = 1 or c = 1 is the first node, 2 the last), for
%      all three coefficient types and both G and D, with both ICCs; plus the
%      residual contrast SD (stored as sige_pt, which nothing prints). Interior
%      grid nodes are printed by psyrat_report but are not covered. The
%      surface stores no SEM, so none is recorded.
%      The REFERENCE PROFILE (every moderator at zero) is recorded too, because
%      the adopted gate names it as a gated profile. Its values are NOT YET
%      PRINTED by the toolbox: the summary stores the surface only at grid
%      nodes, so unless zero is a grid node there is no stored number
%      (has_stored_comparator false). Its two checks are regression guards
%      against a future change in the calculator, not verification: (a) the
%      reduction equals what the calculator itself returned at that point (the
%      same expression on the same vector), and (b) grid independence: the
%      draws and numbers at the axis 0 equal, exactly, those at the first node
%      of the axis [0, z1(1)] (and [0, z2(1)]). Neither can fail under the
%      current calculator, which evaluates each node independently. When zero
%      is a grid node, the stored number is used as a real comparator as well.
% (ii) Every row of the variance-component table, from 'return_draws'.
% (iii) Analysis 16: every participant's G, D, both ICCs and both SEMs, at the
%      selected coefficient type (the only one the participant table holds).
%
%CLASSES. The class of a variance-table row is assigned by the explicit symbol
%list in local_class_map below, never from the values. A symbol that matches no
%entry, or more than one, sets seam_ok = false. The list covers every symbol
%local_gamma_difftrt_varcomp_table_ls (psyrat_dynrel_summary) emits for one and
%two moderators on the nonconcurrent path, plus the analysis-16 row
%rho_sigma1,sigma2.
% 'bounded'  - in [0,1]: G, D, ICCg, ICCd (surface and participants). A
%              coefficient is exactly 0 when its universe-score variance is 0.
% 'positive' - NONNEGATIVE support, not strictly positive. A consumer MUST
%              handle an exact zero before any ratio or log transform.
%              Can be exactly zero (a sum or product of terms that are zero
%              when a facet SD draw is zero; the validator admits SD = 0):
%                sigma^2_X_delta(0) and sigma^2_X,k(0) for X = p,i,o,pt,po,io;
%                R_k(0); every log-scale SD s_X,k (X = p,sigma,i,o,pt,po,io).
%              Strictly positive in exact arithmetic (they contain an
%              exponential or the observation variance; floating-point
%              underflow to zero remains possible in extreme draws):
%                Q_k(0); sigma^2_pto,e,k(0); sigma^2_pto,e_delta(0);
%                sigma_k(0); the surface residual SD (sige); SEMg and SEMd.
% 'signed'   - covariances, correlations, intercepts, slopes and log-scale
%              parameters. Correlations are bounded on [-1,1] but are treated
%              on the signed scale.
%
%COST, for one call (any number of requested strata):
% - three full summaries (CE, CS, CES), each over EVERY stratum, the full grid
%   (ngrid nodes per axis), every participant table and the variance table:
%   about three default summaries. The participant tables at the two
%   coefficient types that are not printed are computed and discarded:
%   psyrat_dynrel_summary offers no option to skip them.
% - three one-draw summaries with ngrid 1 (order probes for the table and the
%   participants): negligible.
% - per requested stratum, at the full draw count: per coefficient type one
%   corner call (2^ndim nodes) and two reference calls (1 and 2^ndim nodes),
%   that is 3 x (1 + 2 x 2^ndim) node evaluations; for analysis 16 one more
%   participant table at the selected type. Plus nine one-draw surface calls.
% Memory: one draws-by-1 copy per record. Per stratum there are
% 12 x (1 + 2^ndim) surface records, 1 + 2^ndim residual-SD records, one per
% table row (64 with one moderator, 72 with two, plus 1 for analysis 16) and 6
% per participant; at 8,000 draws each record is 64 kB (about 66 MB for one
% stratum with two moderators and 150 participants).
%
% See also PSYRAT_DYNREL_SUMMARY, PSYRAT_REL_DIFFDYNREL_TRT_NONCONCURRENT_GAMMA_LS,
% PSYRAT_SSREL_DIFFDYNREL_TRT_GAMMA_LS, PSYRAT_GAMMA_DIFFTRT_METRICS.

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

if nargin < 2; s = []; end
if nargin < 3 || isempty(sel); sel = struct(); end

%A one-element result for early refusals. Values that may be non-scalar are
%wrapped in a cell so that struct() cannot turn Q into a struct array.
Q = local_empty_result(REL,s);

%---- 1. Design gate: the same condition psyrat_dynrel_summary uses to route a
%result to the Gamma 15/16 branch (its isgamma_difftrt_nc flag).
if ~local_is_gamma_difftrt(REL)
    Q.reasons = {'not_gamma_difftrt'};
    return
end
Q.analysis = REL.analysis;

%---- 2. Settings. Unknown fields are refused rather than ignored.
allowed = {'CI','ngrid','obs','nocc','reltype','surface_target','fault'};
if ~isstruct(sel) || ~isscalar(sel)
    Q.reasons = {'bad_sel:sel must be a scalar struct'};
    return
end
extra = setdiff(fieldnames(sel),allowed);
if ~isempty(extra)
    Q.reasons = strcat('unknown_sel_field:',extra(:)');
    return
end
C = struct();
C.ci_in     = local_field(sel,'CI',.95);
C.ngrid     = local_field(sel,'ngrid',25);
C.obs_in    = local_field(sel,'obs',[]);
C.nocc_in   = local_field(sel,'nocc',[]);
C.reltype   = local_field(sel,'reltype',3);
C.target_in = local_field(sel,'surface_target',[]);
fault       = local_field(sel,'fault','');
if isstring(fault) && isscalar(fault); fault = char(fault); end
if ~(isnumeric(C.reltype) && isscalar(C.reltype) && any(C.reltype == [1 2 3]))
    Q.reasons = {'bad_reltype:reltype must be 1, 2 or 3'};
    return
end
faults = {'swap_stratum','swap_corner','drop_row_draws','truncate_draws', ...
    'unknown_symbol','permute_draws','late_error'};
if ~isempty(fault) && ~(ischar(fault) && any(strcmp(fault,faults)))
    if ischar(fault); what = fault; else; what = ['<' class(fault) '>']; end
    Q.reasons = {['unknown_fault:' what]};
    return
end
C.fault = fault;
shared = {};
if ~isempty(fault)
    %Test seam only: marks the result untrustworthy whatever else happens.
    shared{end+1} = ['fault_injected:' fault];
end

%---- 3. Strata.
nstrata = 0;
if isfield(REL,'out') && isstruct(REL.out) && isfield(REL.out,'labels')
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
    Q.reasons = [shared, {sprintf(['bad_stratum_index:s must be ''all'' or ' ...
        'integers in 1..%d'],nstrata)}];
    return
end
strata = reshape(strata,1,[]);

%---- 4. Shared work: the three summaries whose numbers are stored, and the
%one-draw summaries that serve as order probes for the table and participants.
C.rtags = {'CE','CS','CES'};
summ = cell(1,3);
summ_err = '';
try
    for k = 1:3
        summ{k} = psyrat_dynrel_summary(REL,'CI',C.ci_in,'ngrid',C.ngrid, ...
            'obs',C.obs_in,'nocc',C.nocc_in,'reltype',k, ...
            'surface_target',C.target_in,'return_draws',true);
    end
catch err
    summ_err = sprintf('calculator_error:%s:%s',err.identifier,err.message);
end

probe = struct('rows',{},'summ',{});
probe_err = '';
if isempty(summ_err)
    try
        %Probe positions per stratum: first, one fixed interior, last.
        n_t = zeros(1,nstrata);
        for t = 1:nstrata
            n_t(t) = size(cell2mat(REL.out.b{t}),1);
        end
        rows = [ones(1,nstrata); max(1,ceil(n_t/2)); n_t];
        S0 = summ{C.reltype};
        for j = 1:3
            Rj = local_cut_draws(REL,rows(j,:));
            %ngrid 1: the table and the participant table do not depend on
            %the grid, and one node keeps the probe summary cheap.
            probe(j).rows = rows(j,:); %#ok<AGROW>
            probe(j).summ = psyrat_dynrel_summary(Rj,'CI',C.ci_in,'ngrid',1, ...
                'obs',C.obs_in,'nocc',C.nocc_in,'reltype',C.reltype, ...
                'surface_target',S0.surface_target); %#ok<AGROW>
        end
    catch err
        probe_err = sprintf('draw_order_check_error:%s:%s',err.identifier,err.message);
    end
end

%---- 5. One element of Q per requested stratum.
Qs = repmat(local_empty_result(REL,[]),1,numel(strata));
for m = 1:numel(strata)
    st_index = strata(m);
    Qm = local_empty_result(REL,st_index);
    Qm.analysis = REL.analysis;
    reasons = shared;
    qs = local_empty_quantities();
    if ~isempty(summ_err)
        reasons{end+1} = summ_err; %#ok<AGROW>
    else
        if ~isempty(probe_err); reasons{end+1} = probe_err; end %#ok<AGROW>
        %local_one_stratum catches its own errors, so the records and reasons
        %it gathered before an error are returned with the error appended.
        [qs,reasons,Qm] = local_one_stratum(REL,st_index,summ,probe,C,qs,reasons,Qm);
    end
    reasons = local_record_checks(qs,Qm.ndraws,reasons);
    Qm.quantities = qs;
    Qm.reasons = unique(reasons,'stable');
    Qm.seam_ok = isempty(Qm.reasons);
    Qs(m) = Qm;
end
Q = Qs;
end

%=========================================================================
function [qs,reasons,Qm] = local_one_stratum(REL,s,summ,probe,C,qs,reasons,Qm)
%Every record of stratum s, with the comparisons that need the summaries.
%The whole body sits in one try (left unindented to keep it readable against
%its earlier version): qs, reasons and Qm are this function's outputs and keep
%what was built before an error, so an error confined to this stratum fails
%this stratum only and returns its partial records and earlier reasons.
try
fault = C.fault;
rtags = C.rtags;
reltype = C.reltype;
S0 = summ{reltype};
st = S0.strata(s);
%The comparator stratum is s itself. The swap_stratum test seam points it at
%another stratum, which the self-check must then catch.
s_cmp = s;
if strcmp(fault,'swap_stratum'); s_cmp = mod(s,numel(S0.strata)) + 1; end
ndim = S0.ndim;
ci = S0.ci;
Qm.ci = ci;
Qm.surface_target = S0.surface_target;
Qm.obs_ev = st.obs_ev;
Qm.nocc = st.nocc;
Qm.z1 = st.z1;
Qm.z2 = st.z2;

%Settings that do not depend on the coefficient type must agree across the
%three summaries; otherwise the three are not one run's numbers.
for k = 1:3
    sk = summ{k}.strata(s);
    if ~isequal(sk.z1,st.z1) || ~isequal(sk.z2,st.z2)
        reasons{end+1} = sprintf('summaries_disagree:axes (%s)',rtags{k}); %#ok<AGROW>
    end
    if ~isequal(sk.obs_ev,st.obs_ev) || ~isequal(sk.nocc,st.nocc) || ...
            ~isequal(summ{k}.surface_target,S0.surface_target) || ...
            ~isequal(summ{k}.ci,ci)
        reasons{end+1} = sprintf('summaries_disagree:counts, target or ci (%s)',rtags{k}); %#ok<AGROW>
    end
    if ~isequal(sk.varcomp,st.varcomp)
        reasons{end+1} = sprintf('varcomp_depends_on_reltype:%s',rtags{k}); %#ok<AGROW>
    end
end

%The draw arrays, read exactly as the summary reads them, and the calculator
%arguments the summary builds (same names, same values).
A = local_stratum_draws(REL,s);
ndraws = size(A.b,1);
Qm.ndraws = ndraws;
args = local_calc_args(A,ndim,st.nocc,ci);
%Probe positions of this stratum and the order-check tolerances (see THE
%COMPARISON RULE in the header): TOL_ROW for values computed draw by draw
%without a matrix product, TOL_MATVEC for z-dependent values with two
%moderators.
TOL_ROW = 1e-12;
TOL_MATVEC = 1e-9;
have_probe = numel(probe) == 3;
pidx = [];
if have_probe; pidx = [probe(1).rows(s) probe(2).rows(s) probe(3).rows(s)]; end
ztol = TOL_ROW;
if ndim == 2; ztol = TOL_MATVEC; end

%---- (i) Group surface.
%Corner nodes: first and last node of each axis (unique, so a one-node axis
%gives one corner rather than two records with the same name).
ia = unique([1 numel(st.z1)]);
if ndim == 2; ic = unique([1 numel(st.z2)]); else; ic = 1; end
%Zero as a grid node, if it is one, gives the reference a stored comparator.
i0 = find(st.z1 == 0,1);
j0 = 1;
if ndim == 2; j0 = find(st.z2 == 0,1); end
zero_is_node = ~isempty(i0) && ~isempty(j0);

surfq = {'G','G','coeff','Generalizability'; 'D','D','coeff','Dependability'; ...
    'ICCg','G','icc','ICC (rel)'; 'ICCd','D','icc','ICC (abs)'};
for k = 1:3
    stk = summ{k}.strata(s_cmp);   %comparator: the stored surface of type k
    sargs = [args,{'reltype',k,'obs',st.obs_ev,'surface_target',S0.surface_target}];

    %Order probes: one one-draw call per probe position on the axes that hold
    %the corners and zero, [z1(ia) 0] (and [z2(ic) 0]); the reference is the
    %last node of each.
    pdr = cell(1,3);
    if have_probe
        for j = 1:3
            pargs = local_calc_args(local_rows(A,pidx(j)),ndim,st.nocc,ci);
            pargs = [pargs,{'reltype',k,'obs',st.obs_ev,'surface_target',S0.surface_target}]; %#ok<AGROW>
            if ndim == 1
                [~,pdr{j}] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(pargs{:}, ...
                    'z1',[st.z1(ia) 0]);
            else
                [~,pdr{j}] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(pargs{:}, ...
                    'z1',[st.z1(ia) 0],'z2',[st.z2(ic) 0]);
            end
        end
    end
    iref = numel(ia) + 1;
    jref = 1; if ndim == 2; jref = numel(ic) + 1; end

    %Corners, in one call on the two-node axes.
    if ndim == 1
        [~,dc] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:},'z1',st.z1(ia));
    else
        [~,dc] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:}, ...
            'z1',st.z1(ia),'z2',st.z2(ic));
    end
    for a = 1:numel(ia)
        for c = 1:numel(ic)
            i = ia(a); j = ic(c);
            %Comparator node; the swap_corner test seam mirrors it along z1.
            icmp = i;
            if strcmp(fault,'swap_corner'); icmp = ia(numel(ia)+1-a); end
            if ndim == 1
                prof = sprintf('corner_%d',a);
                z = st.z1(i);
            else
                prof = sprintf('corner_%d%d',a,c);
                z = [st.z1(i) st.z2(j)];
            end
            for m = 1:size(surfq,1)
                x = dc.(surfq{m,2}).(surfq{m,3})(:,a,c);
                name = sprintf('surface.%s.%s.%s',rtags{k},prof,surfq{m,1});
                if strcmp(fault,'permute_draws') && k == 1 && a == 1 && c == 1 && m == 1
                    x = flipud(x);   %test seam: a reversed vector, same reductions
                end
                [pt,ll,ul] = local_reduce_interval(x,ci);
                stored = stk.(surfq{m,1});
                printed = [local_at(stored.pt,icmp,j,ndim), ...
                    local_at(stored.ll,icmp,j,ndim),local_at(stored.ul,icmp,j,ndim)];
                qs(end+1) = local_quantity(name,surfq{m,4},'bounded',prof,k,z, ...
                    x,pt,ll,ul,printed,true(1,3)); %#ok<AGROW>
                if have_probe
                    pv = cellfun(@(d) d.(surfq{m,2}).(surfq{m,3})(1,a,c),pdr);
                    reasons = local_order_check(reasons,name,x,pidx,pv,ztol);
                end
            end
            if k == reltype
                %The residual contrast SD does not depend on the coefficient
                %type; it is recorded once, from the selected type's call.
                x = dc.sige(:,a,c);
                name = sprintf('surface.%s.sige',prof);
                [pt,ll,ul] = local_reduce_interval(x,ci);
                printed = [local_at(S0.strata(s_cmp).sige_pt,icmp,j,ndim) NaN NaN];
                qs(end+1) = local_quantity(name,'sige_pt','positive',prof,NaN,z, ...
                    x,pt,ll,ul,printed,[true false false]); %#ok<AGROW>
                if have_probe
                    pv = cellfun(@(d) d.sige(1,a,c),pdr);
                    reasons = local_order_check(reasons,name,x,pidx,pv,ztol);
                end
            end
        end
    end

    %Reference profile: every moderator at zero (A), and the same point as the
    %first node of a two-node axis (B). Regression guards only (see the header).
    if ndim == 1
        [rA,dA] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:},'z1',0);
        [rB,dB] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:},'z1',[0 st.z1(1)]);
        z = 0;
    else
        [rA,dA] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:},'z1',0,'z2',0);
        [rB,dB] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(sargs{:}, ...
            'z1',[0 st.z1(1)],'z2',[0 st.z2(1)]);
        z = [0 0];
    end
    for m = 1:size(surfq,1)
        xA = dA.(surfq{m,2}).(surfq{m,3})(:,1,1);
        xB = dB.(surfq{m,2}).(surfq{m,3})(:,1,1);
        [pt,ll,ul] = local_reduce_interval(xA,ci);
        name = sprintf('surface.%s.reference.%s',rtags{k},surfq{m,1});
        calcA = rA.(surfq{m,1}); calcB = rB.(surfq{m,1});
        reasons = local_reference_checks(reasons,name,[pt ll ul], ...
            [calcA.pt calcA.ll calcA.ul],[calcB.pt(1) calcB.ll(1) calcB.ul(1)], ...
            xA,xB,true(1,3));
        [printed,has] = deal(nan(1,3),false(1,3));
        if zero_is_node
            stored = stk.(surfq{m,1});
            printed = [local_at(stored.pt,i0,j0,ndim), ...
                local_at(stored.ll,i0,j0,ndim),local_at(stored.ul,i0,j0,ndim)];
            has = true(1,3);
        end
        qs(end+1) = local_quantity(name,surfq{m,4},'bounded','reference',k,z, ...
            xA,pt,ll,ul,printed,has); %#ok<AGROW>
        if have_probe
            pv = cellfun(@(d) d.(surfq{m,2}).(surfq{m,3})(1,iref,jref),pdr);
            reasons = local_order_check(reasons,name,xA,pidx,pv,ztol);
        end
    end
    if k == reltype
        xA = dA.sige(:,1,1); xB = dB.sige(:,1,1);
        [pt,ll,ul] = local_reduce_interval(xA,ci);
        name = 'surface.reference.sige';
        reasons = local_reference_checks(reasons,name,[pt ll ul], ...
            [rA.sige_pt NaN NaN],[rB.sige_pt(1) NaN NaN],xA,xB,[true false false]);
        [printed,has] = deal(nan(1,3),false(1,3));
        if zero_is_node
            printed = [local_at(S0.strata(s_cmp).sige_pt,i0,j0,ndim) NaN NaN];
            has = [true false false];
        end
        qs(end+1) = local_quantity(name,'sige_pt','positive','reference',NaN,z, ...
            xA,pt,ll,ul,printed,has); %#ok<AGROW>
        if have_probe
            pv = cellfun(@(d) d.sige(1,iref,jref),pdr);
            reasons = local_order_check(reasons,name,xA,pidx,pv,ztol);
        end
    end
end

%---- (ii) Variance-component table, row for row with its draws.
T = st.varcomp;
Tc = S0.strata(s_cmp).varcomp;
if ~isfield(st,'varcomp_draws')
    reasons{end+1} = 'varcomp_draws_missing:the summary attached no draws';
    D = cell(height(T),1);
else
    D = st.varcomp_draws;
end
%Test seams on the table (each must be caught below).
switch fault
    case {'drop_row_draws','late_error'}; D{1} = [];
    case 'truncate_draws'; D{2} = D{2}(1:end-1);
    case 'unknown_symbol'; T.symbol{3} = 'sigma^2_unlisted(0)';
    case 'permute_draws';  D{4} = flipud(D{4});
end
if ~iscell(D) || numel(D) ~= height(T)
    reasons{end+1} = sprintf('varcomp_draws_count_mismatch:%d draws cells for %d rows', ...
        numel(D),height(T));
end
classmap = local_class_map();
ciedge = (1-ci)/2;   %the accumulator's own expression (local_vc_accumulator)
for r = 1:height(T)
    sym = T.symbol{r};
    name = ['varcomp.' sym];
    [cls,why] = local_class_of_symbol(sym,classmap);
    if ~isempty(why); reasons{end+1} = why; end %#ok<AGROW>
    if r <= height(Tc)
        printed = [Tc.estimate(r) Tc.ci_lower(r) Tc.ci_upper(r)];
        has = true(1,3);
    else
        printed = nan(1,3); has = false(1,3);
        reasons{end+1} = ['comparator_missing:' name]; %#ok<AGROW>
    end
    x = [];
    if iscell(D) && r <= numel(D); x = D{r}; end
    if local_is_draw_vector(x)
        %Reduced as stored, in the accumulator's form: mean, and two
        %scalar-probability quantile calls.
        pt = mean(x);
        ll = quantile(x,ciedge);
        ul = quantile(x,1-ciedge);
        x = x(:);
    else
        reasons{end+1} = ['table_row_without_draws:' name]; %#ok<AGROW>
        x = []; pt = NaN; ll = NaN; ul = NaN;
    end
    qs(end+1) = local_quantity(name,T.component{r},cls,'table',NaN,[], ...
        x,pt,ll,ul,printed,has); %#ok<AGROW>
    if have_probe && ~isempty(x)
        %Table rows are evaluated at z = 0, draw by draw, without a matrix
        %product: TOL_ROW for every design.
        pv = nan(1,3);
        for j = 1:3
            Tp = probe(j).summ.strata(s).varcomp;
            if r <= height(Tp); pv(j) = Tp.estimate(r); end
        end
        reasons = local_order_check(reasons,name,x,pidx,pv,TOL_ROW);
    end
end

%Test seam 'late_error': an error raised after the surface and table records
%(and after the early reason it planted in the table) were built, to show that
%they are returned with the error appended.
if strcmp(fault,'late_error')
    error('dynrel:seamtestlateerror','Test seam: error raised late in a stratum.');
end

%---- (iii) Analysis 16 participants, at the selected coefficient type.
if strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt')
    ssinfo = REL.out.ssinfo{s};
    pargs = [args,{'reltype',reltype, ...
        'er_ss1',cell2mat(REL.out.er_var_ss1{s}), ...
        'er_ss2',cell2mat(REL.out.er_var_ss2{s}),'idtable',ssinfo}];
    [~,~,pd] = psyrat_ssrel_diffdynrel_trt_gamma_ls(pargs{:});
    if strcmp(fault,'permute_draws'); pd.G.coeff(:,1) = flipud(pd.G.coeff(:,1)); end
    P = st.ssrel_table;
    Pc = S0.strata(s_cmp).ssrel_table;
    nsub = size(pd.G.coeff,2);
    if height(P) ~= nsub
        reasons{end+1} = sprintf('participant_count_mismatch:%d table rows, %d draw columns', ...
            height(P),nsub);
    end
    %SCHEMA check only: P and pd.id both copy REL.out.ssinfo{s}, so this cannot
    %detect a column swap; the per-participant comparisons below do that.
    if ~isequal(P.id,pd.id) || ~isequal(P.id2,pd.id2)
        reasons{end+1} = 'participant_schema_mismatch:stored identifiers and draw identifiers differ';
    end
    partq = {'G','G','coeff','gen','bounded'; 'D','D','coeff','dep','bounded'; ...
        'ICCg','G','icc','iccg','bounded'; 'ICCd','D','icc','iccd','bounded'; ...
        'SEMg','G','sem','sem_gen','positive'; 'SEMd','D','sem','sem_dep','positive'};
    for c = 1:min(nsub,height(P))
        idstr = local_id_string(P.id(c));
        prof = ['participant:' idstr];
        for m = 1:size(partq,1)
            x = pd.(partq{m,2}).(partq{m,3})(:,c);
            [pt,ll,ul] = local_reduce_interval(x,ci);
            name = sprintf('participant.%s.%s',idstr,partq{m,1});
            stem = partq{m,4};
            if c <= height(Pc)
                printed = [Pc.([stem '_pt'])(c) Pc.([stem '_ll'])(c) Pc.([stem '_ul'])(c)];
                has = true(1,3);
            else
                printed = nan(1,3); has = false(1,3);
                reasons{end+1} = ['comparator_missing:' name]; %#ok<AGROW>
            end
            qs(end+1) = local_quantity(name,stem,partq{m,5},prof,reltype,[], ...
                x,pt,ll,ul,printed,has); %#ok<AGROW>
            if have_probe
                pv = nan(1,3);
                for j = 1:3
                    Pp = probe(j).summ.strata(s).ssrel_table;
                    if c <= height(Pp); pv(j) = Pp.([stem '_pt'])(c); end
                end
                reasons = local_order_check(reasons,name,x,pidx,pv,ztol);
            end
        end
    end
end
catch err
    %An error confined to this stratum: the records and reasons gathered
    %before it stay in the outputs, and the error is appended as a reason.
    reasons{end+1} = sprintf('calculator_error:%s:%s',err.identifier,err.message);
end
end

%=========================================================================
function reasons = local_record_checks(qs,ndraws,reasons)
%Checks that apply to every record of one stratum.
for q = 1:numel(qs)
    x = qs(q).draws;
    if ~isempty(x) && (~local_is_draw_vector(x) || numel(x) ~= ndraws)
        reasons{end+1} = sprintf('draws_length_mismatch:%s (%d draws, %d stored)', ...
            qs(q).name,numel(x),ndraws); %#ok<AGROW>
    end
    has = qs(q).has_printed;
    red = [qs(q).pt qs(q).ll qs(q).ul];
    if any(has) && ~isequal(red(has),qs(q).printed(has))
        reasons{end+1} = ['printed_mismatch:' qs(q).name]; %#ok<AGROW>
    end
end
names = {qs.name};
if ~isempty(names)
    [un,~,idx] = unique(names);
    dup = un(accumarray(idx(:),1) > 1);
    for d = 1:numel(dup)
        reasons{end+1} = ['duplicate_name:' dup{d}]; %#ok<AGROW>
    end
end
end

function reasons = local_order_check(reasons,name,x,pidx,pv,tol)
%Draw-order probe: x(pidx) must equal pv, the values recomputed from the
%probed draws alone, under the one rule of the header:
%   abs(a - b) <= tol * max(abs(a),abs(b)) + realmin.
%A NaN on either side fails (the comparison is false), which fails closed.
if isempty(x) || numel(x) < max(pidx)
    reasons{end+1} = ['draw_order_mismatch:' name];
    return
end
xs = reshape(x(pidx),1,[]);
pv = reshape(pv,1,[]);
ok = all(abs(xs - pv) <= tol .* max(abs(xs),abs(pv)) + realmin);
if ~ok
    reasons{end+1} = ['draw_order_mismatch:' name];
end
end

function Q = local_empty_result(REL,s)
%One element of the output with every field present.
analysis = '';
if isstruct(REL) && isscalar(REL) && isfield(REL,'analysis') && ischar(REL.analysis)
    analysis = REL.analysis;
end
Q = struct('seam_ok',false,'reasons',{{}},'ci',NaN,'analysis',analysis, ...
    'stratum',{s},'ndraws',NaN,'surface_target','','obs_ev',[],'nocc',[], ...
    'z1',[],'z2',[],'quantities',local_empty_quantities());
end

function tf = local_is_gamma_difftrt(REL)
%Mirror of psyrat_dynrel_summary's isgamma_difftrt_nc condition.
tf = isstruct(REL) && isscalar(REL) && isfield(REL,'analysis') && ...
    isfield(REL,'family') && strcmp(REL.family,'gamma') && ...
    isfield(REL,'gammascale') && isequal(REL.gammascale,2) && ...
    any(strcmp(REL.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
end

function v = local_field(sel,name,default)
%sel.name when present, else the summary's default.
if isfield(sel,name)
    v = sel.(name);
else
    v = default;
end
end

function f = local_draw_fields()
%The per-draw REL.out fields the summary's Gamma 15/16 branch reads.
f = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id','sd_trl','sd_occ', ...
    'sd_tid','sd_oid','sd_to','cor_t','cor_o','cor_pt','cor_po','cor_ot', ...
    'er_var_ss1','er_var_ss2'};
end

function R = local_cut_draws(REL,rows)
%REL with every per-draw array of stratum t cut to the single draw rows(t).
%Fields the summary does not read are left as they are.
R = REL;
for f = local_draw_fields()
    if ~isfield(R.out,f{1}); continue; end
    for t = 1:numel(R.out.(f{1}))
        v = R.out.(f{1}){t};
        R.out.(f{1}){t} = v(rows(t),:,:);
    end
end
end

function A = local_stratum_draws(REL,s)
%The draw arrays of stratum s, read exactly as psyrat_dynrel_summary reads them
%in its Gamma 15/16 branch.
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

function A = local_rows(A,p)
%The same arrays at draw p only (row p of each, every other dimension kept).
f = fieldnames(A);
for k = 1:numel(f)
    A.(f{k}) = A.(f{k})(p,:,:);
end
end

function args = local_calc_args(A,ndim,nocc,ci)
%Calculator arguments as psyrat_dynrel_summary builds them for 15/16.
args = {'b',A.b,'b_sigma',A.bsig,'b_dim',A.bdim,'b_sigma_dim',A.bsigdim, ...
    'sd_id',A.sdid,'cor_id',A.corid,'sd_trl',A.sdtrl,'sd_occ',A.sdocc, ...
    'sd_tid',A.sdtid,'sd_oid',A.sdoid,'sd_to',A.sdto, ...
    'cor_t',A.cort,'cor_o',A.coro,'cor_pt',A.corpt,'cor_po',A.corpo,'cor_ot',A.corot, ...
    'ndim',ndim,'nocc',nocc,'CI',ci};
end

function [pt,ll,ul] = local_reduce_interval(x,ci)
%The reduction of psyrat_gamma_difftrt_metrics (localSummary) and of
%sige_pt in psyrat_rel_diffdynrel_trt_gamma_ls: mean, and ONE quantile call with
%the probability pair. The form is kept identical to the source because the
%comparison with the stored number is exact.
edge = (1-ci)/2;
interval = quantile(x,[edge 1-edge]);
pt = mean(x);
ll = interval(1);
ul = interval(2);
end

function v = local_at(M,i,j,ndim)
%Element of a stored surface: a 1 x nz1 row for one moderator, nz1 x nz2 for two.
if ndim == 1
    v = M(i);
else
    v = M(i,j);
end
end

function reasons = local_reference_checks(reasons,name,red,calcA,calcB,xA,xB,mask)
%Reference profile, REGRESSION GUARDS (they cannot fail under the current
%calculator): (1) the reduction equals what the calculator itself returned at
%that point; (2) grid independence: the draws, and the calculator's numbers, at
%axis 0 equal those at the first node of the axis [0, z(1)].
if ~isequal(red(mask),calcA(mask))
    reasons{end+1} = ['reference_calculator_mismatch:' name];
end
if ~isequal(xA,xB) || ~isequal(red(mask),calcB(mask))
    reasons{end+1} = ['reference_grid_dependence:' name];
end
end

function tf = local_is_draw_vector(x)
tf = isnumeric(x) && isreal(x) && isvector(x) && ~isempty(x);
end

function idstr = local_id_string(id)
%A participant identifier as text, whatever the type of the id column.
if iscell(id); id = id{1}; end
idstr = char(string(id));
end

function q = local_quantity(name,label,cls,profile,reltype,z,x,pt,ll,ul,printed,has)
%One record. Built in one place so that every element has the same field order.
q = struct('name',name,'label',label,'class',cls,'profile',profile, ...
    'reltype',reltype,'z',z,'draws',x,'pt',pt,'ll',ll,'ul',ul, ...
    'printed',printed,'has_printed',has,'has_stored_comparator',any(has));
end

function qs = local_empty_quantities()
qs = struct('name',{},'label',{},'class',{},'profile',{},'reltype',{},'z',{}, ...
    'draws',{},'pt',{},'ll',{},'ul',{},'printed',{},'has_printed',{}, ...
    'has_stored_comparator',{});
end

function map = local_class_map()
%EXPLICIT SYMBOL-TO-CLASS MAP for the Gamma 15/16 variance-component table.
%Each row: an anchored regular expression over the printed symbol, the class,
%and what the matching rows are. Built from local_gamma_difftrt_varcomp_table_ls
%(nonconcurrent path) and local_subj_scale_varcomp_gamma in
%psyrat_dynrel_summary. Facet tags: p person, i trial, o occasion, pt trial x
%person, po occasion x person, io trial x occasion. Slope index k is 1 for one
%moderator and 1..3 for two (dim1, dim2, dim1 x dim2).
%'positive' means NONNEGATIVE support; the third column says which rows can be
%exactly zero (see CLASSES in the header).
map = { ...
    '^sigma\^2_(p|i|o|pt|po|io)_delta\(0\)$', 'positive', 'facet difference variance at z = 0; nonnegative, can be zero'; ...
    '^sigma\^2_(p|i|o|pt|po|io),[12]\(0\)$',  'positive', 'facet variance of one event at z = 0; nonnegative, can be zero'; ...
    '^sigma_(p|i|o|pt|po|io),12\(0\)$',       'signed',   'cross-event facet covariance at z = 0'; ...
    '^R_[12]\(0\)$',                          'positive', 'highest-order mean variance at z = 0; nonnegative, can be zero'; ...
    '^Q_[12]\(0\)$',                          'positive', 'observation variance at z = 0; strictly positive'; ...
    '^sigma\^2_pto,e,[12]\(0\)$',             'positive', 'residual variance of one event at z = 0; strictly positive'; ...
    '^sigma_pto,12\(0\)$',                    'signed',   'highest-order mean covariance at z = 0'; ...
    '^sigma\^2_pto,e_delta\(0\)$',            'positive', 'residual difference variance at z = 0; strictly positive'; ...
    '^alpha_[12]\(0\)$',                      'signed',   'log-mean intercept'; ...
    '^logsigma_[12]\(0\)$',                   'signed',   'log residual-SD intercept'; ...
    '^sigma_[12]\(0\)$',                      'positive', 'residual SD at z = 0; strictly positive'; ...
    '^s_(p|sigma|i|o|pt|po|io),[12]$',        'positive', 'log-scale SD of a random effect; nonnegative, can be zero'; ...
    '^rho_(p|i|o|pt|po|io)$',                 'signed',   'cross-event correlation (log scale)'; ...
    '^rho_ps,[12]$',                          'signed',   'within-event person mean<->log-SD correlation'; ...
    '^rho_sigma1,sigma2$',                    'signed',   'cross-event person scale correlation (analysis 16)'; ...
    '^b_dim,[12]_[123]$',                     'signed',   'log-mean slope'; ...
    '^b_sigma_dim,[12]_[123]$',               'signed',   'log residual-SD slope'};
end

function [cls,why] = local_class_of_symbol(sym,map)
%Exactly one map entry must match; no default class exists.
hit = false(size(map,1),1);
for k = 1:size(map,1)
    hit(k) = ~isempty(regexp(sym,map{k,1},'once'));
end
cls = ''; why = '';
if ~any(hit)
    why = ['unknown_symbol:' sym];
elseif sum(hit) > 1
    why = ['ambiguous_symbol:' sym];
else
    cls = map{hit,2};
end
end
