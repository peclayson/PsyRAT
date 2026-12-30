function lines = psyrat_provenance_lines(psyrat_data,varargin)
%Standard run-provenance lines for exported-table headers and the headless
%report writer.
%
%lines = psyrat_provenance_lines(psyrat_data)
%lines = psyrat_provenance_lines(psyrat_data,'label_current',tf)
%
%Returns a cell column of char rows recording the reproducibility-relevant
%settings for a run: the measurement (score column), the estimation seed, the engine that produced it, whether
%the priors were the PsyRAT defaults, those of an earlier version, or
%customized, the convergence verdict,
%the CmdStan divergent-transition count, the engine-appropriate interval width the
%summary was built at (when a summary records one), and (test-retest only)
%which of the three coefficient estimands was selected. These are appended to
%the table-specific header block each exporter already builds, so a saved
%table carries enough provenance to be interpreted on its own.
%
%Every line is best-effort: a field that is absent (for example in a legacy
%saved file produced before a field existed) yields a "not recorded" or "not
%assessed" line rather than an error, so adding these lines can never break a
%table export.
%
%Input
% psyrat_data - toolbox data structure after estimation; reads psyrat_data.rel
%   (.seed, .analysis, .diffrescor, .engine, .family, .dispersion, .priors, .out.conv.converged,
%   .out.conv.data, .out.conv.ndivergent) and, for the two-facet designs only,
%   psyrat_data.relsummary (.reltype, .gcoeff, .noccmode, .nocc). The
%   relsummary read is the sole exception to the rel-only rule below: reltype
%   is a view-time selection stored on the summary, so it exists nowhere on
%   rel, and it is gated so no other design is affected. The measurement is
%   read from psyrat_data.proc.measheader.
%
%Optional input (Gamma analyses 15/16 only; second review of 0ca2128,
%finding 5)
% 'label_current', tf - logical scalar. The caller's decision, taken IN THIS
%   CALL'S EXPORT for THIS result (psyrat_data.rel), of
%   psyrat_gamma_difftrt_qualification('label_current',L,rel) for the label
%   it passes as psyrat_data.gamma_difftrt_label. Passing it is an assertion
%   by the caller that the decision was taken for this result in this export;
%   the lines then follow it and do not ask the resolver again (one hash per
%   export, and the caller's own label lines and these lines cannot
%   disagree). false withholds the label (Development-only wording); true
%   prints it when its result key matches this result. Omitted, the label is
%   asked about here, as before. Any other value is ignored (asked here).
%
%Output
% lines - N-by-1 cell array of char strings.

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

lines = cell(0,1);
rel = local_rel(psyrat_data);

% Measurement (score column). A run over several measures gives files that differ
% in nothing else (G183).
lines{end+1,1} = ['Measurement: ' local_measurement(psyrat_data)];

% Estimation seed.
if isfield(rel,'seed') && ~isempty(rel.seed)
    lines{end+1,1} = sprintf('Seed: %d', rel.seed);
else
    lines{end+1,1} = 'Seed: not recorded';
end

% Analysis design label. Without it, exports of the same dataset under
% different designs are indistinguishable on their face.
if isfield(rel,'analysis') && ~isempty(rel.analysis)
    lines{end+1,1} = sprintf('Analysis: %s', char(string(rel.analysis)));
else
    lines{end+1,1} = 'Analysis: not recorded';
end
lines = [lines; local_residual_covariance(rel)];

% Estimation engine (cmdstan / hmc / fitlme). Defaults to cmdstan when the
% field is absent, matching the runconfig writer's convention for legacy runs.
if isfield(rel,'engine') && ~isempty(rel.engine)
    lines{end+1,1} = sprintf('Estimation engine: %s', char(rel.engine));
    % Within-chain threading, only when it was actually enabled: the threaded
    % models use reduce_sum, whose partitioning the scheduler chooses, so the
    % draws of such a run are not bit-reproducible and the header must say so
    % (audit 2026-09-05). Unthreaded runs print nothing here, so their headers
    % are unchanged.
    if isfield(rel,'withinchain_enabled') && isequal(rel.withinchain_enabled,true) && ...
            isfield(rel,'threads_per_chain') && ~isempty(rel.threads_per_chain)
        lines{end+1,1} = sprintf(['Within-chain threads per chain: %d ', ...
            '(reduce_sum partitioning; draws not bit-reproducible across runs)'], ...
            rel.threads_per_chain);
    end
else
    lines{end+1,1} = 'Estimation engine: cmdstan';
end

bootlines = psyrat_bootstrap_lines(rel);
lines = [lines; bootlines(:)];
if isfield(rel,'engine') && strcmpi(rel.engine,'fitlme')
    if strcmp(psyrat_interval_label(rel),'Confidence interval')
        lines{end+1,1} = ['Interval methods: generalized pivotal for eligible 95% CE and CS absolute SEM ' ...
            'on complete observed panels (1st and 96th percentiles); parametric bootstrap for other intervals.'];
    else
        lines{end+1,1} = 'Interval method: approximate frequentist parametric bootstrap (REML)';
    end
    if isfield(rel,'engine_meta') && isfield(rel.engine_meta,'coefficient_point_estimator') && ...
            strcmp(rel.engine_meta.coefficient_point_estimator,'original_reml')
        valid = true;
        if isfield(rel.engine_meta,'fits')
            valid = arrayfun(@(f) f.original.valid,rel.engine_meta.fits);
        end
        lines{end+1,1} = 'G/D point estimate: coefficient evaluated at original REML variance components';
        if ~any(valid)
            lines{end} = 'G/D point estimate: mean of accepted bootstrap coefficients (the original REML fit failed)';
        elseif ~all(valid)
            lines{end} = [lines{end} '; mean of accepted bootstrap coefficients where the original fit failed'];
        end
    else
        lines{end+1,1} = 'G/D point estimate: mean of accepted bootstrap coefficients';
    end
end

% Observation likelihood family. Gaussian is the historical default; a line is
% emitted only for a non-Gaussian family so existing Gaussian output stays
% byte-identical (absence/empty == Gaussian, matching the engine-defaults-to-
% cmdstan convention above). The gamma family stores observed-score-scale
% SD-equivalents in the standard REL.out slots, so without this label a reader
% cannot tell a gamma table from a Gaussian one. Normalize to a trimmed char
% first so a string-typed empty ("") is treated as absent (best-effort contract)
% rather than emitting a blank "Likelihood family:" line.
famstr = '';
if isfield(rel,'family') && ~isempty(rel.family)
    famstr = strtrim(char(string(rel.family)));
end
if ~isempty(famstr) && ~strcmpi(famstr,'gaussian')
    lines{end+1,1} = sprintf('Likelihood family: %s', local_family_label(famstr));
end

lines = [lines; psyrat_gaussian9_notes(rel)];

% Gamma dispersion-heterogeneity diagnostics. The marginal (estimand #2)
% observation term rescales the per-cell residual by F = exp(0.5*s_v^2 - 2*cov_pv),
% built from the person log-nu SD (s_v) and the person mean<->log-nu covariance.
% Surface s_v, the mean-dispersion correlation, and the implied F so a reader can
% tell whether the correction is data-driven or (with a weakly identified s_v)
% prior-driven. F near 1 means the marginal correction is negligible (dispersion
% roughly homogeneous), i.e. the population-nu plug-in would have been adequate.
if ~isempty(famstr) && strcmpi(famstr,'gamma')
    lines = [lines; local_gamma_dispersion_lines(rel)];
    lines = [lines; local_gamma_center_lines(rel)];
end

% RESTRICTED maturity disclosure for the gamma two-facet designs (analyses 14,
% 25 and 27; queue row 3a, owner rulings 2-4 of 2026-09-21). Keyed on the family
% AND an exact analysis label, never on gammascale: both the location-scale and
% the log-nu arm are in scope, and gammascale is stamped on every run
% (including Gaussian ones), so reading it would gain nothing and could misfire.
% Its own block, like the modular-cut lines below, because
% local_gamma_dispersion_lines returns early for results whose dispersion
% struct is absent (a legacy file), and the label must not depend on that.
if ~isempty(famstr) && strcmpi(famstr,'gamma')
    lines = [lines; local_gamma_twofacet_restriction_lines(rel)];
end

% Gamma analysis 20 is not to be reported (G181). The words come from
% psyrat_gamma20_notice, shared with the main window and the figure.
notice = psyrat_gamma20_notice(rel);
if ~isempty(notice)
    lines{end+1,1} = notice;
end

%New 15/16 target has its own schema and no cut-posterior dependence stage.
if strcmpi(famstr,'gamma') && isfield(rel,'analysis') && ...
        any(strcmp(rel.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'})) && ...
        isfield(rel,'gammascale') && isequal(rel.gammascale,2) && ...
        isfield(rel,'out') && isfield(rel.out,'gamma_difftrt_target')
    newlines = {};
    try
        psyrat_gamma_difftrt_target(rel); %coherent with the actual result
        %Unit 9: the label printed here is the label of the SUMMARY the caller
        %displays or exports (psyrat_data.gamma_difftrt_label, attached by the
        %viewer's export and by psyrat_report), so that one export never holds
        %two labels. Without it (any other caller, a legacy route) nothing
        %more is claimed: the development-only wording, as before. Its own
        %try: a failure keeps the carrier exactly as before.
        %Unit 9b (external review u09, finding 2): a label is NEVER read from
        %the saved result (the resolver never writes one there), and a label
        %on psyrat_data is printed only when it was resolved for THIS result:
        %its result_key equals the key of psyrat_data.rel
        %(psyrat_gamma_difftrt_qualification 'result_key'). Otherwise, and on
        %any failure, the development-only wording stands.
        %Second review of 999267d, findings 4 and 7: the key tells results
        %apart by their b draws only, so a label that shows a validated label
        %is printed only while the result and the installed summary code it
        %was resolved with still hold: the resolver's service 'label_current'
        %(psyrat_gamma_difftrt_qualification; a label without a validated
        %label passes it at no cost).
        %Second review of 0ca2128, finding 5: the caller's decision, when it
        %passes one ('label_current' option, header), replaces the question.
        decided = [];
        if numel(varargin) >= 2 && ischar(varargin{1}) && ...
                strcmpi(varargin{1},'label_current') && ...
                islogical(varargin{2}) && isscalar(varargin{2})
            decided = varargin{2};
        end
        carrier = rel.out;
        if isfield(carrier,'gamma_difftrt_label')
            carrier = rmfield(carrier,'gamma_difftrt_label');
        end
        try
            if isstruct(psyrat_data) && isfield(psyrat_data,'gamma_difftrt_label') && ...
                    isstruct(psyrat_data.gamma_difftrt_label) && ...
                    isscalar(psyrat_data.gamma_difftrt_label) && ...
                    isfield(psyrat_data.gamma_difftrt_label,'result_key')
                key = psyrat_gamma_difftrt_qualification('result_key',rel);
                if isempty(decided)
                    current = @() isequal(psyrat_gamma_difftrt_qualification( ...
                        'label_current',psyrat_data.gamma_difftrt_label,rel),true);
                else
                    current = @() decided;
                end
                if ischar(key) && ~isempty(key) && ...
                        strcmp(psyrat_data.gamma_difftrt_label.result_key,key) && ...
                        current()
                    carrier.gamma_difftrt_label = psyrat_data.gamma_difftrt_label;
                end
            end
        catch
            %keep the carrier without a label (fails closed)
        end
        newlines = psyrat_gamma_difftrt_lines(carrier, ...
            strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt'));
    catch
        %Best-effort provenance never relabels a malformed or foreign marker.
        %The numerical summary refuses that marker with a precise error.
    end
    %An active summary may override the stored surface target. Only the
    %summary caption names the evaluated surface; base provenance is timeless.
    newlines(startsWith(newlines,'Surface:')) = [];
    lines = [lines; newlines];
    if ~isempty(newlines) && local_has(rel,{'priors','gamma','dynamic_trt_tail_scale'})
        occ = local_occ_prior(rel);   %empty for a result fitted before ruling R1
        if isempty(occ)
            lines{end+1,1} = sprintf(['Log-scale SD prior: half-Student-t(3) core times ' ...
                'exp(-(SD/c)^4), fixed c = %.17g (Gamma analyses 15/16 only).'], ...
                rel.priors.gamma.dynamic_trt_tail_scale);
        else
            lines{end+1,1} = sprintf(['Log-scale SD prior: half-Student-t(3) core times ' ...
                'exp(-(SD/c)^4) for every SD except the two occasion SDs, fixed c = %.17g ' ...
                '(Gamma analyses 15/16 only).'],rel.priors.gamma.dynamic_trt_tail_scale);
            lines{end+1,1} = sprintf(['Occasion SD prior (both events): %s core times ' ...
                'exp(-(SD/c)^4) (Gamma analyses 15/16 only).'],occ.label);
        end
    end
    if ~isempty(newlines)
        evidence = psyrat_gamma_difftrt_output_evidence(rel);
        if ~isempty(evidence)
            lines = [lines; struct2cell(evidence)];
        end
        %Ruling R3: few-occasion notice, after the SD-prior lines when they are
        %present and before the center lines.
        lines = [lines; local_gamma_difftrt_fewocc_lines(rel)];
        lines = [lines; local_gamma_difftrt_center_lines(rel)];
    end
end

% Modular cut-copula disclosure (any gamma design storing REL.out.copula;
% today analyses 19/20). MUST be its own block, not a
% branch of local_gamma_dispersion_lines: that subfunction returns empty for
% these designs (they store no out.gamma/gamma_disp dispersion struct), so its
% is_diff_copula branch can never fire here. The cut-posterior status is the
% defining inferential fact of these designs -- rho_e is estimated conditionally
% on retained margin draws with no feedback, so intervals are not full
% joint-posterior credible intervals -- and the stage's header requires the
% labels to reach every output surface.
if ~isempty(famstr) && strcmpi(famstr,'gamma')
    lines = [lines; local_modular_cut_lines(rel)];
end

% Nonconcurrent-DoD disclosure (analyses 28/29). UNCONDITIONAL on family since
% the Gaussian arm shipped (2026-08-20 owner ruling): the block is
% presence-keyed on out.dod_labels and returns empty for every other run, so
% all other output stays byte-identical - but a family gate here would silently
% strip the counterfactual-estimand disclosure from a Gaussian DoD result, the
% exact class of drift the B15 review caught on the estimand note.
lines = [lines; local_nonconcurrent_dod_lines(rel)];

% Gamma analysis 21 (participant-specific residual correlation under Gamma
% margins): the frozen specification, what each stage did, whether the run
% matched the evaluated configuration, the population spread statistic with
% its calibrated decision, and the input fingerprint. Presence-keyed on
% out.ssrho, so every other header is unchanged.
lines = [lines; local_gamma_ssrho_lines(rel)];

% One-facet trial main effect (sigma_i). Emitted ONLY when sigma_i is absent or
% identically zero, mirroring the emit-only-when-notable convention used for the
% family line above so existing output stays byte-identical in the normal case.
% It matters because absolute error is what separates dependability from
% generalizability: with sigma_i = 0 the two coefficients are equal to the last
% bit, so a "Dependability" heading on such a table is unearned and a reader
% cannot tell that from the number alone.
lines = [lines; local_sigtrl_lines(rel)];

% Test-retest coefficient estimand: which of CE / CS / CES was selected, the
% error type, and n'_o. Emitted only for designs that record a reltype, so
% one-facet, splits and dynamic output stays byte-identical (same emit-only-
% when-applicable convention as the family and sigma_i lines above). It matters
% because the three coefficients are not near-neighbors -- on one dataset the
% same components gave 0.40 / 0.35 / 0.24 -- and nothing else in an exported
% two-facet table records which one produced the number.
lines = [lines; local_coef_lines(psyrat_data)];

% The coefficient holds at the mean or the median trial count (G237).
lines = [lines; local_central_count_line(psyrat_data)];

% Credible-interval width (G41). Every interval in a summary-derived table was
% computed at relsummary.ciperc, but no header line recorded it, so a saved
% table's intervals could not be interpreted on their own (and a
% psyrat_report run at a different 'CI' could put two widths in one export
% with nothing in the file saying so -- the report now discloses that case in
% its own header note). Emitted only when a built summary records the width
% (the same emit-only-when-applicable convention as the coefficient line
% above), so exports from structs with no relsummary are unchanged.
if isstruct(psyrat_data) && isfield(psyrat_data,'relsummary') && ...
        isfield(psyrat_data.relsummary,'ciperc') && ...
        isnumeric(psyrat_data.relsummary.ciperc) && ...
        isscalar(psyrat_data.relsummary.ciperc) && ...
        ~isnan(psyrat_data.relsummary.ciperc)
    lines{end+1,1} = psyrat_interval_level(rel,psyrat_data.relsummary.ciperc,true);
end

% Priors: default vs custom relative to the toolbox defaults.
lines{end+1,1} = local_priors_line(rel);

%Shared diagnostic scope/quality is identical in saved notices and exports.
lines=[lines;psyrat_diagnostic_lines(rel)];
lines=[lines;local_convergence_extremes(rel)];

% A partial count is a lower bound and the total remains unassessed.
[nd, known, conflict, saved] = psyrat_result_divergences(rel);
partial = psyrat_partial_divergences(rel);
if ~isempty(partial)
    %Paired Gamma 17/18: this line names the strata and replaces the totals.
    lines{end+1,1} = partial;
    saved = NaN; conflict = false;
elseif isnan(nd)
    line = 'Divergent transitions: not assessed';
    if known > 0
        line = sprintf('%s (at least %.0f recorded)',line,known);
    end
    lines{end+1,1} = line;
else
    lines{end+1,1} = sprintf('Divergent transitions: %.0f',nd);
end
if isnan(nd) && saved > 0
    lines{end+1,1} = sprintf('The saved count of %.0f divergent transitions could not be verified.',saved);
end
if conflict
    lines{end+1,1} = 'The saved divergence total disagrees with the per-fit counts.';
end

% Constants excluded from the convergence gate (Q6b, 2026-09-11): emitted only
% when psyrat_checkconv stamped a non-empty list, so every other header is
% unchanged.
if local_has(rel,{'out','conv','excluded'}) && iscell(rel.out.conv.excluded) && ...
        ~isempty(rel.out.conv.excluded)
    ex = cellfun(@char, rel.out.conv.excluded(:)', 'UniformOutput', false);
    lines{end+1,1} = sprintf('Recorded diagnostic exclusions: %d (%s)', ...
        numel(ex), strjoin(ex, ', '));
end
end

%-------------------------------------------------------------------------
% Local helpers
%-------------------------------------------------------------------------
function rel = local_rel(psyrat_data)
if isstruct(psyrat_data) && isfield(psyrat_data,'rel') && isstruct(psyrat_data.rel)
    rel = psyrat_data.rel;
else
    rel = struct();
end
end

function tf = local_has(s,path)
%True when the nested field path exists on struct s.
tf = true;
for k = 1:numel(path)
    if isstruct(s) && isfield(s,path{k})
        s = s.(path{k});
    else
        tf = false;
        return;
    end
end
end

function lines = local_gamma_difftrt_center_lines(rel)
%Data-derived intercept prior centers stored with a Gamma 15/16 result (owner
%ruling R2, 2026-11-16): the log of each event's sample mean and that plus
%0.5*log(2/nu) at the reference dispersion, one line per fitted stratum, with
%the seven significant digits CmdStan received. A result fitted before the
%ruling used fixed centers and stores none; it gets one line naming the fixed
%centers recorded in its priors. Provenance is best-effort: fields that cannot
%be read print nothing and never raise.
lines = cell(0,1);
try
    if ~isfield(rel.out,'mu_prior_center') || ~isfield(rel.out,'log_sigma_prior_center')
        %Fitted before the ruling: fixed centers, as recorded in the priors.
        if local_has(rel,{'priors','gamma','mu_center'}) && local_has(rel,{'priors','gamma','sigma_center'})
            fixed = {rel.priors.gamma.mu_center,rel.priors.gamma.sigma_center};
            if all(cellfun(@(v) isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v),fixed))
                lines{end+1,1} = sprintf(['Intercept prior centers (fixed; result fitted before ' ...
                    'the data-derived centers of 2026-11-16): log mean %.6g, log residual SD %.6g, ' ...
                    'both events.'],fixed{1},fixed{2});
            end
        end
        return;
    end
    mu = rel.out.mu_prior_center; ls = rel.out.log_sigma_prior_center;
    readable = @(v) isnumeric(v) && isreal(v) && ismatrix(v) && size(v,1) == 2 && ...
        ~isempty(v) && all(isfinite(v(:)));
    if ~readable(mu) || ~readable(ls) || size(mu,2) ~= size(ls,2), return; end
    nstrata = size(mu,2);
    for g = 1:nstrata
        events = {'1','2'};
        if isfield(rel.out,'elabels') && iscell(rel.out.elabels) && ...
                size(rel.out.elabels,1) == 2 && size(rel.out.elabels,2) >= g
            events = cellfun(@(x) char(string(x)),rel.out.elabels(:,g)','UniformOutput',false);
        end
        where = '';
        if nstrata > 1
            name = sprintf('%d',g);
            if isfield(rel.out,'glabels') && iscell(rel.out.glabels) && numel(rel.out.glabels) >= g
                name = char(string(rel.out.glabels{g}));
            end
            where = sprintf(', stratum %s',name);
        end
        lines{end+1,1} = sprintf(['Intercept prior centers (data-derived; Gamma analyses ' ...
            '15/16 only)%s: log mean %.7g and %.7g, log residual SD %.7g and %.7g ' ...
            '(events %s and %s).'],where,mu(1,g),mu(2,g),ls(1,g),ls(2,g),events{1},events{2}); %#ok<AGROW>
    end
catch
    lines = cell(0,1);
end
end

function lines = local_gamma_difftrt_fewocc_lines(rel)
%Few-occasion notice for a Gamma 15/16 result (owner ruling R3, 2026-11-16): one
%line when any fitted stratum has fewer than five occasion levels, a
%precautionary disclosure threshold. The count is REL.out.nocc, written at fit
%time: the number of distinct occasion levels each fitted stratum had, one entry
%per stratum. It is not the D-study occasion count a summary projects to. The
%count validation, the stratum naming and the text all live in
%psyrat_gamma_difftrt_fewocc, which the viewer and the fit-time console notice
%also use, so the surfaces cannot drift apart. For every input that printed the
%notice before that function existed, this prints the same line byte for byte
%(TestGammaDifftrtFewOccasionNotices compares with the committed file).
%
%Added 2026-11-19: when the count is missing or cannot be read, one disclosure
%line says that the few-occasion check is unavailable, where this used to print
%nothing. Silence would read as "five or more", which an unreadable count does
%not show. That line is only ever printed where nothing was printed before, and
%it does not begin with "Few occasions". Provenance is best-effort: this never
%raises.
lines = cell(0,1);
try
    F = psyrat_gamma_difftrt_fewocc(rel);
    if ~isempty(F.header)
        lines{end+1,1} = F.header;
    elseif ~isempty(F.header_unavailable)
        lines{end+1,1} = F.header_unavailable;
    end
catch
    lines = cell(0,1);
end
end

function occ = local_occ_prior(rel)
%Occasion-SD prior core recorded with a Gamma 15/16 result, or [] when the
%stored priors predate ruling R1 (2026-11-16) or cannot be read. Provenance is
%best-effort and never errors.
occ = [];
if local_has(rel,{'priors','gamma','dynamic_trt_occ_sd_family'}) && ...
        local_has(rel,{'priors','gamma','dynamic_trt_occ_sd_scale'})
    try
        occ = psyrat_gamma_difftrt_occ_prior(rel.priors.gamma);
    catch
        occ = [];
    end
end
end

function lines = local_coef_lines(psyrat_data)
%Coefficient-estimand line for the two-facet (test-retest) designs.
%
%This helper takes psyrat_data rather than rel because reltype/gcoeff/n'_o live
%on relsummary, not rel -- they are view-time selections, not estimation
%settings. psyrat_trt_coeflabel returns '' for any struct that records no
%reltype, which is the gate: every one-facet, splits and dynamic export
%contributes no line and is unchanged.
lines = {};
lbl = psyrat_trt_coeflabel(psyrat_data);
if ~isempty(lbl)
    lines{end+1,1} = sprintf('Coefficient: %s', lbl);
end
end

function lines = local_central_count_line(psyrat_data)
%Mean or median: which trial count the overall coefficient was evaluated at
%(G237). The summary stores the count itself, next to the mean and the median, so
%the choice is read by comparison. Analyses 6 and 25 average the participants' own
%coefficients, and the designs without this summary store no count: no line.
lines = {};
rel = local_rel(psyrat_data);
if ~local_has(psyrat_data,{'relsummary','group'}) || ~isstruct(psyrat_data.relsummary.group) || ...
        (isfield(rel,'analysis') && any(strcmp(rel.analysis,{'ic_sserrvar','trt_sserrvar'})))
    return;
end
ismean = []; ismedian = []; difference = '';
for g = psyrat_data.relsummary.group(:)'
    if isfield(g,'event') && isstruct(g.event)
        for ev = g.event(:)'
            used = [];
            if local_has(ev,{'dep','meas'}), used = ev.dep.meas;
            elseif local_has(ev,{'rel','meas'}), used = ev.rel.meas;
            end
            if isempty(used) || ~local_has(ev,{'trlinfo','mean'}) || ~local_has(ev,{'trlinfo','med'})
                continue;
            end
            ismean(end+1) = isequal(used,ev.trlinfo.mean); %#ok<AGROW>
            ismedian(end+1) = isequal(used,ev.trlinfo.med); %#ok<AGROW>
        end
    end
    if local_has(g,{'diffscore','obsbasis','centmeas'})   %analysis 8
        difference = g.diffscore.obsbasis.centmeas;
    end
end
across = 'across participants';
if isfield(rel,'analysis') && strcmp(rel.analysis,'trt_diff')
    across = 'across participants (each participant''s mean count per occasion)';
elseif isfield(rel,'analysis') && contains(rel.analysis,'trt')
    across = [across ' and occasions'];
end
if isempty(ismean)
    return;
elseif all(ismean) && all(ismedian)
    text = ['mean and median ' across ' are the same'];
elseif all(ismean)
    text = ['mean ' across];
elseif all(ismedian)
    text = ['median ' across];
else
    return;   %an older or damaged summary
end
if strcmp(difference,'median') && all(ismean)
    text = [text ' for single events, median for the difference score'];
end
splits = 1;
if isfield(rel,'splits'), splits = rel.splits; end
labels = psyrat_unitlabels(splits);
lines{1,1} = sprintf('%s count behind the overall coefficient: %s',labels.Unit,text);
end

function lines = local_convergence_extremes(rel)
%Largest R-hat and smallest effective sample size over all fits (G194). Constants
%have NaN for both and are left out, as in psyrat_checkconv. No line when a
%parameter could not be assessed: psyrat_storeconv and its siblings then store a
%row with an R-hat of Inf. A fitlme result holds a placeholder table instead.
lines = {};
if ~local_has(rel,{'out','conv','data'}) || ...
        (isfield(rel,'engine') && strcmpi(rel.engine,'fitlme'))
    return;
end
tables = rel.out.conv.data;
if ~iscell(tables) || isempty(tables), return; end
if ~all(cellfun(@iscell,tables(:))), tables = {tables}; end   %one fit
ess = []; rhat = [];
for k = 1:numel(tables)
    tbl = tables{k};
    for j = 2:size(tbl,1)
        if size(tbl,2) < 3 || ~isnumeric(tbl{j,2}) || ~isscalar(tbl{j,2}) || ...
                ~isnumeric(tbl{j,3}) || ~isscalar(tbl{j,3})
            continue;
        end
        ess(end+1) = tbl{j,2}; rhat(end+1) = tbl{j,3}; %#ok<AGROW>
    end
end
constant = isnan(ess) & isnan(rhat);
ess = ess(~constant); rhat = rhat(~constant);
if ~isempty(ess) && all(isfinite([ess rhat]))
    lines{1,1} = sprintf('Largest R-hat: %.4f; smallest effective sample size: %.0f', ...
        max(rhat),floor(min(ess)));
end
end

function s = local_priors_line(rel)
if isfield(rel,'engine') && strcmpi(rel.engine,'fitlme')
    s = 'Priors: not used (REML estimation); configured values are for Bayesian replay';
    return;
end
if ~isfield(rel,'priors') || isempty(rel.priors)
    s = 'Priors: not recorded';
    return;
end
try
    %Every result stores the priors of all families, so both steps are needed.
    %At most one of them names an earlier default: the first in a gamma result,
    %the second in a Gaussian one.
    [p,unknown] = local_drop_unknown_priors(rel.priors);
    [p,fixed] = local_blank_fixed_centers(p,rel);
    [p,earlier] = local_earlier_mean_prior(p,rel);
    if fixed, earlier = 'prior center of the mean score fixed at 5.5'; end
    custom = ~local_priors_are_default(p,rel);
    if custom
        s = 'Priors: custom (see run-config sidecar for full specification)';
    elseif isempty(earlier)
        s = 'Priors: PsyRAT defaults';
    else
        s = sprintf('Priors: PsyRAT defaults before version 0.1.2-beta (%s)',earlier);
    end
    if ~isempty(unknown) && custom
        s = [s '; not known to PsyRAT and not used: ' strjoin(unknown,', ')];
    elseif ~isempty(unknown)
        s = sprintf('Priors: custom names not known to PsyRAT and not used (%s); all priors at %s', ...
            strjoin(unknown,', '),extractAfter(s,'Priors: '));
    end
catch
    s = 'Priors: recorded (see run-config sidecar for full specification)';
end
end

function [p,unknown] = local_drop_unknown_priors(p)
%Take out the prior names that PsyRAT does not know and list them (G209). The fit
%did not read them: a misspelled single.sigu was fitted with the default sig_u.
%No name was ever removed from the defaults, so a known older name cannot appear
%here. The models of gamma 15 and 16 read dynamic_trt_fixed_centers, which has no
%default (their calibration passes it), so it stays.
unknown = {};
if ~isstruct(p) || ~isscalar(p), return; end
d = psyrat_default_priors;
d.gamma.dynamic_trt_fixed_centers = [];
for fam = fieldnames(p)'
    if ~isfield(d,fam{1})
        unknown{end+1} = fam{1}; %#ok<AGROW>
        p = rmfield(p,fam{1});
    elseif isstruct(p.(fam{1})) && isscalar(p.(fam{1}))
        names = setdiff(fieldnames(p.(fam{1})),fieldnames(d.(fam{1})),'stable')';
        unknown = [unknown strcat(fam{1},'.',names)]; %#ok<AGROW>
        p.(fam{1}) = rmfield(p.(fam{1}),names);
    end
end
end

function [p,earlier] = local_earlier_mean_prior(p,rel)
%Version 0.1.2-beta changed the default prior for means: the SD of each event's
%mean in a Gaussian difference score went from 5 (diff.b, diff_trt.b) or 10
%(dod.b_cell) to 100, and analyses 5 and 24, whose mean had a flat prior, got
%trt.mu. A result with the earlier value was fitted with the PsyRAT defaults of
%its day, not with a custom set. Put today's value in its place, so that
%local_priors_are_default compares the rest as before, and return the earlier
%prior as text if the fitted analysis reads it. (For the other analyses nothing
%changed.)
earlier = '';
d = psyrat_default_priors;
changed = {'diff','b',5; 'diff_trt','b',5; 'dod','b_cell',10; 'trt','mu',[]};
for k = 1:size(changed,1)
    [fam,fld,old] = changed{k,:};
    if isfield(p,fam)   %a family that was not stored yet had the earlier default
        stored = [];
        if isfield(p.(fam),fld), stored = p.(fam).(fld); end
        if ~isequal(stored,old), continue; end   %today's default or a custom value
        p.(fam).(fld) = d.(fam).(fld);
    end
    if ~strcmp(fam,local_mean_prior_family(rel))
        continue;
    elseif isempty(old)
        earlier = 'mean of the scores: flat';
    else
        earlier = sprintf('mean of each event: normal with mean 0 and SD %d',old);
    end
end
end

function fam = local_mean_prior_family(rel)
%The prior family that holds the changed prior for the mean in the fitted
%program, or '' where that prior did not change (gamma, and single events except
%in analyses 5 and 24). A single event or a pair shown from analysis 9 names the
%fitted analysis in dod_virtual_source.
fitted = '';
if isfield(rel,'dod_virtual_source')
    fitted = rel.dod_virtual_source;
elseif isfield(rel,'analysis')
    fitted = rel.analysis;
end
fam = '';
if isfield(rel,'family') && strcmpi(rel.family,'gamma')
    return;
elseif strcmp(fitted,'ic_dodiff')
    fam = 'dod';
elseif any(strcmp(fitted,{'trt','trt_splits'}))
    fam = 'trt';
elseif contains(fitted,'diff') && contains(fitted,'trt') && ~contains(fitted,'dodiff')
    fam = 'diff_trt';
elseif contains(fitted,'diff')
    fam = 'diff';   %one occasion, and analyses 28 and 29
end
end

function tf = local_priors_are_default(p,rel)
%A stored prior set counts as the defaults when every family it carries equals
%the current default for that family. A family ABSENT from the stored set is at
%its default by construction: before a family is exposed on
%psyrat_default_priors its builder hard-codes the very numbers the default
%block later records (priors.dod, 2026-09-05), so a result saved before that
%exposure must not print as custom when it is reopened. A family the defaults
%do not know, or any field that differs, is custom. Field order is ignored, as
%isequal ignores it, so a jsondecode'd replay compares the same way. On legacy
%designs, a struct with no families passes vacuously as defaults, which is also
%what merging it over the defaults would fit; the engine never stores one
%(REL.priors is the merged full set), so that case is documentary only.
%Two defaults have changed since. local_earlier_mean_prior and
%local_blank_fixed_centers put today's default in the place of the earlier one
%before this comparison.
d = psyrat_default_priors;
tf = isstruct(p) && isscalar(p);
if ~tf
    return;
end
%The tail regulator was introduced only for Gamma15/16. Its absence in a
%legacy saved gamma-prior block must not relabel an otherwise default run.
%For the new designs, however, its omission is not evidence of the fitted
%prior: require explicit recording, even if the whole gamma block is absent.
requires_tail = isfield(rel,'family') && strcmpi(strtrim(char(string(rel.family))),'gamma') && ...
    isfield(rel,'analysis') && any(strcmp(rel.analysis, ...
    {'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
%The same holds for the occasion-SD core fields of ruling R1 (2026-11-16): a
%15/16 result that does not record them was fitted under the earlier core.
newfields = {'dynamic_trt_tail_scale','dynamic_trt_occ_sd_family','dynamic_trt_occ_sd_scale'};
if requires_tail && (~isfield(p,'gamma') || ~isstruct(p.gamma) || ...
        ~isscalar(p.gamma) || ~all(isfield(p.gamma,newfields)))
    tf = false;
    return;
end
%Since ruling R2 (2026-11-16) the default intercept prior centers of 15/16 are
%derived from the data and stored with the result. A 15/16 result without them
%was fitted with fixed centers, which is not today's default.
if requires_tail && ~(isfield(rel,'out') && isstruct(rel.out) && isscalar(rel.out) && ...
        isfield(rel.out,'mu_prior_center') && isfield(rel.out,'log_sigma_prior_center'))
    tf = false;
    return;
end
fams = fieldnames(p);
for i = 1:numel(fams)
    if ~isfield(d,fams{i})
        tf = false;
        return;
    end
    expected = d.(fams{i});
    if ~requires_tail && strcmp(fams{i},'gamma') && ...
            isstruct(p.gamma) && isscalar(p.gamma)
        %Fields that only analyses 15/16 read, added after a legacy result was
        %saved, are at their defaults by construction for every other design.
        for k = 1:numel(newfields)
            if ~isfield(p.gamma,newfields{k}), expected = rmfield(expected,newfields{k}); end
        end
    end
    if ~isequal(p.(fams{i}),expected)
        tf = false;
        return;
    end
end
end

function [p,earlier] = local_blank_fixed_centers(p,rel)
%The prior centers of the Gamma family are empty by default since they are taken
%from the scores. Earlier versions stored the fixed numbers log(5.5) and
%log(5.5) + 0.5*log(2/18) with every result. Put such a result back to the
%default. EARLIER is true when its model read the numbers, so that the line says
%which default was fitted. Analyses 15, 16, 19 to 21, 28 and 29 and the other
%families never read them.
earlier = false;
if ~isstruct(p) || ~isfield(p,'gamma') || ~isstruct(p.gamma) || ~isscalar(p.gamma) || ...
        ~all(isfield(p.gamma,{'mu_center','sigma_center'})) || isfield(rel,'gamma_prior_centers'), return; end
c = {p.gamma.mu_center,p.gamma.sigma_center};
if ~all(cellfun(@(x) isnumeric(x) && isscalar(x),c)) || abs(c{1} - log(5.5)) > 1e-10 || ...
        abs(c{2} - log(5.5) - 0.5*log(2/18)) > 1e-10, return; end
p.gamma.mu_center = []; p.gamma.sigma_center = [];
name = ''; if isfield(rel,'analysis'), name = char(string(rel.analysis)); end
own = isempty(name) || ~isempty(regexp(name, ...
    '^(ic_diff_dynrel_(sserrvar_)?trt|ic_diff_dynrel_sserrvar(_trt)?_(rescor|rho)|ic_dodiff_dynrel_sserrvar(_trt)?)$','once'));
earlier = ~own && isfield(rel,'family') && strcmpi(strtrim(char(string(rel.family))),'gamma');
end

function lines = local_gamma_center_lines(rel)
%One line with the prior centers of the mean score, for the Gamma designs that
%record them, as scores and not as logs.
lines = {};
if ~isfield(rel,'gamma_prior_centers') || ~isstruct(rel.gamma_prior_centers) || ...
        ~all(isfield(rel.gamma_prior_centers,{'fit','names','mu'})), return; end
rows = rel.gamma_prior_centers;
if local_has(rel,{'priors','gamma','mu_center'}) && ~isempty(rel.priors.gamma.mu_center)
    lines{1,1} = sprintf('Prior center of the mean score, set for this run: %.4g.',exp(rows(1).mu(1)));
    return;
end
parts = {};
for k = 1:numel(rows)
    fit = strrep(char(string(rows(k).fit)),'_;_',' ');
    if strcmp(fit,'none'), fit = ''; end
    for e = 1:numel(rows(k).mu)
        name = ''; if numel(rows(k).mu) > 1, name = char(string(rows(k).names{e})); end
        parts{end+1} = strtrim(sprintf('%s %s %.4g',fit,name,exp(rows(k).mu(e)))); %#ok<AGROW>
    end
end
lines{1,1} = sprintf('Prior center of the mean score, taken from the scores: %s.',strjoin(regexprep(parts,' +',' '),'; '));
end

function lines = local_sigtrl_lines(rel)
%Caveat line for the one-facet trial main effect. Scoped to the two one-facet
%non-difference designs ('ic' and its subject-level twin), because those are the
%analyses whose absolute-vs-relative distinction rests on sigma_i; test-retest,
%splits and dynamic designs partition error differently and would be misdescribed
%by this line. The DoD -> single-event route sets rel.analysis = 'ic', so it is
%covered here.
%
%State is read from rel.out directly rather than from the relsummary backfill,
%so the line does not depend on a summary having been built: an explicit
%sig_trl_source wins; otherwise a present, non-degenerate sig_trl means it was
%estimated, and an absent or all-zero one means the coefficient reduces to the
%pre-sigma_i behavior.
lines = {};
if ~isfield(rel,'analysis') || isempty(rel.analysis) || ...
        ~any(strcmpi(char(string(rel.analysis)),{'ic','ic_sserrvar'}))
    return;
end

if local_has(rel,{'out','sig_trl_source'}) && ~isempty(rel.out.sig_trl_source)
    src = strtrim(char(string(rel.out.sig_trl_source)));
elseif local_has(rel,{'out','sig_trl'})
    st = rel.out.sig_trl;
    if iscell(st)
        st = vertcat(st{:});
    end
    if ~isempty(st) && isnumeric(st) && any(st(:) ~= 0)
        src = 'estimated';
    else
        src = 'legacy_default';
    end
else
    src = 'legacy_default';
end

if strcmpi(src,'estimated')
    return;   % nothing notable: sigma_i was modeled and enters absolute error
end

lines{end+1,1} = ['Trial main effect (sigma_i): NOT estimated for this result ' ...
    '- assumed 0. Absolute error therefore contains no trial term, so the ' ...
    'dependability and generalizability coefficients are numerically identical ' ...
    'here and the "Dependability" label does not reflect an estimated ' ...
    'absolute-error component.'];
end

function lines = local_gamma_dispersion_lines(rel)
%Emit the gamma dispersion-heterogeneity summary (person log-nu SD s_v, the
%mean<->dispersion correlation, and the implied marginal correction factor F),
%read from whichever slot the design populated: rel.out.gamma (one-facet, test-
%retest), rel.out.gamma_disp (difference / difference-of-differences, per-cell),
%or, for the DYNAMIC/conditional gamma designs (analyses 11/14), the per-stratum
%gro_sds/chol_corrmat cells (there is no single rel.out.gamma slot; s_v/rho_pv are
%pooled across strata for this header summary). Draw vectors are summarized by
%their median. Absent diagnostics -> no lines.
lines = {};
%LOCATION-SCALE gamma dynrel (gammascale = 2) first, as its own branch: it has no
%log-nu parameter at all, so none of the s_v / cov_pv / F machinery below applies
%and the quantities it would report do not exist. It is recognized by the
%Gaussian dynrel's slot names (pop_sdlog + b_sigma) appearing on a GAMMA run -
%safe only because the caller has already gated on family = 'gamma'; the same
%slots on a Gaussian run must never reach here.
%
%THIS BRANCH IS TESTED FIRST AND RETURNS, so it - not the absence of pop_lognu -
%is what keeps the log-nu chain below off a location-scale run. (Corrected
%2026-08-05: this note used to say the log-nu chain "would return [] for such a
%run anyway, since local_dynrel_gamma_disp requires out.pop_lognu". True of the
%field, but irrelevant to the outcome, because the chain is never reached while
%this branch fires. Verified by adding pop_lognu = [] to a real location-scale
%layout: the emitted lines are byte-identical.) The pop_lognu absence is a
%SECOND lock that matters only if this branch's four-field gate ever stops
%firing; a run that lost one of those four AND carried a pop_lognu placeholder
%would report "person log-nu SD, s_v" built from gro_sds column 2, which is s_sd.
lsg = local_dynrel_gamma_ls_disp(rel);
if ~isempty(lsg)
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). The residual is modeled directly as sigma(z) rather ' ...
        'than through the dispersion nu, so the dimension slope b_sigma is a ' ...
        'pure residual-SD effect. This is a DIFFERENT ESTIMAND from the ' ...
        'log-nu parameterization (gammascale=1); results from the two are not ' ...
        'comparable.'];
    lines{end+1,1} = sprintf(['Gamma dispersion (person log residual-SD SD, ' ...
        's_sd): median %.3f'], median(lsg.s_sd(:)));
    lines{end+1,1} = sprintf(['Gamma mean-scale correlation (rho_p,sigma): ' ...
        'median %.3f - estimated and reported, but it does NOT enter the ' ...
        'observed-scale conversion, because the residual is independent of ' ...
        'the mean under this parameterization'], median(lsg.rho_ps(:)));
    lines{end+1,1} = sprintf(['Marginal residual correction factor ' ...
        'F = exp(2*s_sd^2): median %.3f (F = 1 is the homogeneous-residual ' ...
        'plug-in)'], median(lsg.disp_factor(:)));
    %The counterpart of the is_dynrel line below, and it says the OPPOSITE
    %thing. Under log-nu every observed-scale term including the residual
    %carries exp(2*alpha(z)), so a mean-level slope cancels. Here the residual
    %is exp(2*log sigma(z) + 2*s_sd^2) and carries no alpha, so it does not.
    %
    %CORRECTED TWICE on 2026-08-05 (increment 8), both times by reading the
    %emitted text rather than by any gate.
    %
    %(a) SCOPE. This line used to enumerate "the between-person and trial
    %components", which are the only two the ONE-FACET design (analysis 11/26)
    %has. This branch now also serves the TWO-FACET dynamic designs (14/27),
    %whose signal side additionally carries occasion and the three two-way
    %interactions - six components, not two. Fixed by not enumerating: "every
    %signal component" is true of both, and stays true of case 12 when it lands.
    %
    %(b) PRECISION. It also said "but the residual does not [carry
    %exp(2*alpha(z))]", which overstates it. The residual is recovered by
    %subtraction as B*(...) + e_cond_var with B = exp(2*alpha + V), so part of it
    %DOES scale with amplitude; what has no counterpart on the signal side is the
    %amplitude-free e_cond_var term, and THAT is what breaks the cancellation.
    %The conclusion was right and the stated reason was not - the same defect
    %class increment 7 recorded. The calculator headers
    %(psyrat_rel_dynrel_gamma_ls, psyrat_rel_dynrel_trt_gamma_ls) already gave
    %the algebra correctly; only this user-facing line was loose.
    lines{end+1,1} = ['Gamma dynamic reliability (location-scale): every ' ...
        'signal component carries exp(2*alpha(z)), but the residual also ' ...
        'carries an amplitude-FREE term exp(2*log sigma(z) + 2*s_sd^2) that ' ...
        'the signal side has no counterpart for, so BOTH the mean slope (b) ' ...
        'and the residual-SD slope (b_sigma) move the conditional ' ...
        'coefficient. The mean-slope cancellation that holds under the log-nu ' ...
        'parameterization does not hold here; report both slope posteriors.'];
    %Subject-level pooled-residual disclosure, analysis 26 (S17-FIX) and, since
    %the Q8 ruling (2026-09-13), analysis 27 with its own pooled term - the
    %highest-order person x occasion x trial mean remainder - keyed on the
    %result's gamma_target stamp: an UNSTAMPED 27 result is summarized under
    %the legacy observation-only scheme and is disclosed as such.
    if local_gamma_is_analysis(rel,'ic_dynrel_sserrvar')
        lines{end+1,1} = ['Gamma subject-level residual (location-scale, ' ...
            'POOLED): each participant''s error is the person-by-trial term ' ...
            'of the log-linked mean surface at their own dimension value (a ' ...
            'POPULATION quantity - the same term the population curve ' ...
            'carries) plus their own conditional variance sigma_s(z)^2. The ' ...
            'participant''s OWN amplitude does not enter. The curve and the ' ...
            'per-participant points remain different estimands - the ' ...
            'population-marginal curve marginalizes the conditional term over ' ...
            'the person residual-SD population and uses a reference trial ' ...
            'count (the per-group median unless overridden) - so points fall ' ...
            'on BOTH sides of the curve; that is not estimation error. The ' ...
            'typical-person companion surface (zero person effects) is the ' ...
            'reference an equal-count zero-effect participant sits on.'];
    elseif local_gamma_is_analysis(rel,'ic_dynrel_sserrvar_trt')
        lines = [lines; local_gamma_trt_subject_scheme_lines(rel,'location-scale')];
    end
    return;
end
%STATIC DIFFERENCE-OF-DIFFERENCES LOCATION-SCALE (analysis 9, gammascale = 2)
%first among the static LS branches. Its own four-column stamp means it cannot be
%confused with either branch below - each of those requires an exact column count
%(two and one respectively) and so already fails closed on a four-cell layout - but
%it is placed first so the reading order matches the fail-closed widths: 4, then 2,
%then 1.
%
%A SEPARATE branch rather than widening the two-event one, deliberately. That
%branch's text is written for exactly two EVENTS ("by event: median %.3f, %.3f");
%analysis 9's four cells are 2 events x 2 conditions combined through the
%c = [1 -1 -1 1] contrast, so calling them events would be wrong, and making the
%existing text variadic would mean editing a working, pinned branch to serve a
%layout it was not written for. One stamp per layout, each failing closed, is the
%convention increments 4 and 5 established.
lsdodg = local_static_gamma_dod_ls_disp(rel);
if ~isempty(lsdodg)
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each cell''s residual is modeled directly as sigma_c ' ...
        'rather than through the dispersion nu, so Var(Y | mu, sigma) = ' ...
        'sigma_c^2 exactly. This is a DIFFERENT ESTIMAND from the older ' ...
        'log-nu parameterization; results from the two are not comparable.'];
    %Per-cell, never pooled, for the same reason the two-event branch reports per
    %event: the cell contrasts are what the design exists to estimate, and the
    %difference-of-differences is built from all four of them at once.
    lines{end+1,1} = sprintf(['Gamma dispersion (person log residual-SD SD, ' ...
        's_sd) by cell: median %.3f, %.3f, %.3f, %.3f'], ...
        median(lsdodg.s_sd(:,1)), median(lsdodg.s_sd(:,2)), ...
        median(lsdodg.s_sd(:,3)), median(lsdodg.s_sd(:,4)));
    lines{end+1,1} = sprintf(['Gamma mean-scale correlation (rho_p,sigma) by ' ...
        'cell: median %.3f, %.3f, %.3f, %.3f - estimated and reported, but it ' ...
        'does NOT enter the observed-scale conversion, because the residual is ' ...
        'independent of the mean under this parameterization'], ...
        median(lsdodg.rho_ps(:,1)), median(lsdodg.rho_ps(:,2)), ...
        median(lsdodg.rho_ps(:,3)), median(lsdodg.rho_ps(:,4)));
    lines{end+1,1} = sprintf(['Marginal residual correction factor ' ...
        'F = exp(2*s_sd^2) by cell: median %.3f, %.3f, %.3f, %.3f (F = 1 is ' ...
        'the homogeneous-residual plug-in)'], ...
        median(lsdodg.disp_factor(:,1)), median(lsdodg.disp_factor(:,2)), ...
        median(lsdodg.disp_factor(:,3)), median(lsdodg.disp_factor(:,4)));
    lines = [lines; local_last_fit_line(rel)];
    %The scientific point for a DIFFERENCE-OF-DIFFERENCES design. The two-event
    %argument applies to every one of the six cell pairs, and the DoD contrast
    %combines all four cells, so there is no cell whose amplitude drops out.
    lines{end+1,1} = ['Gamma difference-of-differences (location-scale): ' ...
        'because log sigma_c = log mu_c + 0.5*log(2) - 0.5*log(nu_c), any ' ...
        'log-nu cell contrast equals 2*(b_j - b_k) - 2*(b_sigma,j - ' ...
        'b_sigma,k), so it moves when the cells differ in AMPLITUDE even at ' ...
        'identical residual precision. The difference-of-differences contrast ' ...
        '(default [1 -1 -1 1]) carries a nonzero weight on every cell, so no ' ...
        'cell''s amplitude cancels out of it. Under this parameterization the ' ...
        'b_sigma contrasts are pure absolute residual-SD contrasts.'];
    lines{end+1,1} = ['Gamma difference-of-differences residual ' ...
        '(non-concurrent): the error covariance between cells is set to zero ' ...
        'because the events are treated as not measured together. Correlating the person scale ' ...
        'effects across cells correlates the residual VARIANCES, not the ' ...
        'residuals. The contrast residual is the weighted sum of the four ' ...
        'per-cell residual variances. A concurrent difference-of-differences ' ...
        'is rejected outright for this design, in either parameterization.'];
    %The increment-6 finding, restated where a user of this design will meet it.
    %It is a property of how the coefficient and the contrast aggregate per-cell
    %error, not of any one run, so it is stated unconditionally rather than
    %gated on a diagnostic.
    lines{end+1,1} = ['Gamma per-cell residual-SD contrasts are noisier than ' ...
        'the coefficient itself: the coefficient depends on the SUM of the ' ...
        'per-cell residuals, where estimation errors partly cancel, while a ' ...
        'contrast depends on their DIFFERENCE, where the same errors compound. ' ...
        'A well-recovered generalizability or dependability estimate is ' ...
        'therefore NOT evidence that the per-cell absolute-precision ' ...
        'comparison is sharp; read the contrast posteriors directly.'];
    return;
end
%STATIC DIFFERENCE LOCATION-SCALE (analyses 7/8, gammascale = 2) next. It must sit
%ABOVE the subject-level LS branch below, because that one would otherwise absorb
%these designs and report them wrongly in three ways: it prints SUBJECT-LEVEL text
%("each participant's residual ... their coefficient") at what is, for analysis 7,
%a GROUP-LEVEL design; it flattens the two events with median(s_sd(:)), reporting
%a pooled median of two different events' scale SDs as though it were one number;
%and it returns, making every difference-score caveat further down unreachable.
%The subject-level branch is additionally tightened to require a single column, so
%it now fails closed rather than silently absorbing a two-event layout.
%
%Keyed on the explicit is_diff stamp (paired with is_ls), not on the column count.
%The stamp is the signature, matching the convention the LS branches already use.
lsdg = local_static_gamma_diff_ls_disp(rel);
if ~isempty(lsdg)
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each event''s residual is modeled directly as sigma_e ' ...
        'rather than through the dispersion nu, so Var(Y | mu, sigma) = ' ...
        'sigma_e^2 exactly. This is a DIFFERENT ESTIMAND from the older ' ...
        'log-nu parameterization; results from the two are not comparable.'];
    %Per-event, never pooled: the two events are the contrast this design exists
    %to estimate, so collapsing them to one median would hide exactly the
    %quantity the parameterization was chosen to separate.
    lines{end+1,1} = sprintf(['Gamma dispersion (person log residual-SD SD, ' ...
        's_sd) by event: median %.3f, %.3f'], ...
        median(lsdg.s_sd(:,1)), median(lsdg.s_sd(:,2)));
    lines{end+1,1} = sprintf(['Gamma mean-scale correlation (rho_p,sigma) by ' ...
        'event: median %.3f, %.3f - estimated and reported, but it does NOT ' ...
        'enter the observed-scale conversion, because the residual is ' ...
        'independent of the mean under this parameterization'], ...
        median(lsdg.rho_ps(:,1)), median(lsdg.rho_ps(:,2)));
    lines{end+1,1} = sprintf(['Marginal residual correction factor ' ...
        'F = exp(2*s_sd^2) by event: median %.3f, %.3f (F = 1 is the ' ...
        'homogeneous-residual plug-in)'], ...
        median(lsdg.disp_factor(:,1)), median(lsdg.disp_factor(:,2)));
    lines = [lines; local_last_fit_line(rel)];
    %The scientific point of this parameterization for a DIFFERENCE design, and it
    %is not the same as the subject-level one below. There the blended contrast is
    %a person contrast; here it is the EVENT contrast, which is the construct.
    lines{end+1,1} = ['Gamma difference score (location-scale): because ' ...
        'log sigma_e = log mu_e + 0.5*log(2) - 0.5*log(nu_e), a log-nu event ' ...
        'contrast (b_nu,2 - b_nu,1) equals 2*(b_2 - b_1) - 2*(b_sigma,2 - ' ...
        'b_sigma,1), so it moves when the two events differ in AMPLITUDE even ' ...
        'at identical residual precision and cannot be read as a precision ' ...
        'contrast. Under this parameterization b_sigma,2 - b_sigma,1 is a pure ' ...
        'absolute residual-SD contrast.'];
    lines{end+1,1} = ['Gamma difference residual (non-concurrent): the ' ...
        'error covariance between the two events is set to zero because the events ' ...
        'are treated as not measured together. Correlating the person scale effects ' ...
        'across events correlates the residual VARIANCES, not the residuals. ' ...
        'The difference residual is sigma^2_Delta = sigma^2_1 + sigma^2_2.'];
    if local_has(rel,{'out','gamma_disp'}) && isstruct(rel.out.gamma_disp) ...
            && isfield(rel.out.gamma_disp,'is_diff_sserr') ...
            && isequal(rel.out.gamma_disp.is_diff_sserr,true)
        lines{end+1,1} = ['Gamma subject-level difference reliability ' ...
            '(location-scale, POOLED): each participant''s per-event residual ' ...
            'is the person-by-trial term of the log-linked mean surface (a ' ...
            'POPULATION quantity - the same term the group residual carries) ' ...
            'plus their own conditional variance read off their own log ' ...
            'residual-SD effect. The participant''s OWN amplitude does NOT ' ...
            'enter their coefficient - unlike under the log-nu ' ...
            'parameterization - so screening participants on subject-level ' ...
            'dependability no longer partly ranks them by amplitude. The ' ...
            'conditional term carries no trial averaging factor, because ' ...
            'sigma has no facet terms; that is the main reason the two ' ...
            'parameterizations give different numbers on the same data.'];
    end
    return;
end
%STATIC SUBJECT-LEVEL LOCATION-SCALE (analyses 6/25, gammascale = 2) next, and it
%must sit above the log-nu chain for the same reason the dynrel LS branch does:
%there is no log-nu parameter, so none of the s_v / cov_pv / F machinery below
%applies. It is recognized by the explicit is_ls stamp the extractor sets rather
%than by slot shapes, because these designs populate pop_sdlog and gro_sds just
%like their log-nu twins and would otherwise be indistinguishable from them.
%
%It CANNOT be confused with the dynrel LS branch above, but NOT because a static
%design never creates out.b_sigma - analyses 7/8 do create that slot (as the
%observed-scale residual encoding, a different quantity from the dynrel dimension
%slope of the same name). The dynrel branch is safe because it requires FOUR
%fields: pop_sdlog, b_sigma, gro_sds AND chol_corrmat. Analyses 6/25 supply the
%first, third and fourth but no b_sigma; analyses 7/8 supply only b_sigma. Do not
%weaken that four-field gate - the dynrel text asserts "BOTH the mean slope and
%the residual-SD slope move the conditional coefficient", which is meaningless for
%any static design.
%
%Without this branch a location-scale case 6/25 run would emit NOTHING: the log-nu
%chain resolves g from fields named s_v/disp_factor, which the LS extractor
%deliberately does not create, so it would fall straight through the empty-g
%return. Silent is better than wrong, but neither is acceptable for an estimand
%this run was explicitly asked for.
lssg = local_static_gamma_ls_disp(rel);
if ~isempty(lssg)
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each participant''s CONDITIONAL (single-trial) ' ...
        'residual is modeled directly as sigma_p rather than through the ' ...
        'dispersion nu, so Var(Y | mu, sigma) = sigma_p^2 exactly. This is a ' ...
        'DIFFERENT ESTIMAND from the older ' ...
        'log-nu parameterization; results from the two are not comparable.'];
    lines{end+1,1} = sprintf(['Gamma dispersion (person log residual-SD SD, ' ...
        's_sd): median %.3f'], median(lssg.s_sd(:)));
    lines{end+1,1} = sprintf(['Gamma mean-scale correlation (rho_p,sigma): ' ...
        'median %.3f - estimated and reported, but it does NOT enter the ' ...
        'observed-scale conversion, because the residual is independent of ' ...
        'the mean under this parameterization'], median(lssg.rho_ps(:)));
    lines{end+1,1} = sprintf(['Marginal residual correction factor ' ...
        'F = exp(2*s_sd^2): median %.3f (F = 1 is the homogeneous-residual ' ...
        'plug-in)'], median(lssg.disp_factor(:)));
    lines = [lines; local_last_fit_line(rel)];
    %The counterpart of the log-nu subject-level caveat further down, and it says
    %the OPPOSITE thing. That one warns that the participant's own amplitude does
    %not cancel; here it does not enter at all. The residual sentence is split by
    %analysis: 6 (one-facet) pools the person x trial mean-surface term (S17-FIX);
    %25 (two-facet) reports person x trial and person x occasion as their own
    %components and, since the Q8 ruling (2026-09-13, gamma_target_version 2),
    %pools the highest-order person x occasion x trial mean remainder R - keyed
    %on the result's gamma_target stamp, so an older (unstamped) 25 result is
    %disclosed as the observation-only encoding it was produced under.
    if strcmpi(char(string(rel.analysis)),'trt_sserrvar')
        lines = [lines; local_gamma_trt_subject_scheme_lines(rel,'location-scale')];
    elseif strcmpi(char(string(rel.analysis)),'ic_sserrvar')
        lines{end+1,1} = ['Gamma subject-level reliability (location-scale, ' ...
            'POOLED): each participant''s residual is the person-by-trial ' ...
            'term of the log-linked mean surface (a POPULATION quantity - the ' ...
            'same term the group residual carries) plus their own conditional ' ...
            'variance read off their own log residual-SD effect. The ' ...
            'participant''s OWN amplitude does NOT enter their coefficient - ' ...
            'unlike under the log-nu parameterization - and the person prior ' ...
            'shrinks toward constant absolute SD rather than constant CV, ' ...
            'matching the Gaussian subject-level model. The conditional term ' ...
            'carries no trial averaging factor, because sigma has no facet ' ...
            'terms; that is the main reason the two parameterizations give ' ...
            'different numbers on the same data.'];
    else
        lines{end+1,1} = ['Gamma subject-level reliability (location-scale): each ' ...
            'participant''s residual is read off their own log residual-SD effect ' ...
            'and never touches the mean, so - unlike the log-nu parameterization - ' ...
            'the participant''s own amplitude does NOT enter their coefficient and ' ...
            'the person prior shrinks toward constant absolute SD rather than ' ...
            'constant CV, matching the Gaussian subject-level model. The residual ' ...
            'also carries no trial/occasion averaging factor, because sigma has no ' ...
            'facet terms; that is the main reason the two parameterizations give ' ...
            'different numbers on the same data.'];
    end
    return;
end
%SUBJECT-LEVEL DYNAMIC DIFFERENCE (analysis 13, location-scale only) first. It is
%the sibling of the case-12 branch immediately below and shares its reasons for
%existing: it must sit above the empty-g return, and it needs its OWN branch rather
%than a widened one, because local_gamma_is_analysis matches EXACTLY and case 13's
%label is 'ic_diff_dynrel_sserrvar', not 'ic_diff_dynrel'. Case 13's gamma init
%block creates sd_id/cor_id/cor_i/er_var_ss1, so the four-field dynrel LS gate
%(pop_sdlog/b_sigma/gro_sds/chol_corrmat) does not fire, and neither does the
%static subject-level difference gate, which keys on is_diff_sserr -- a stamp this
%path does not set. Without this branch a case-13 run emits NO dispersion caveat at
%all, which is the failure mode increment 5 recorded for case 9.
%
%There is no log-nu counterpart: analysis 13 is location-scale only.
if local_gamma_is_analysis(rel,'ic_diff_dynrel_sserrvar')
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each participant''s residual is modeled directly as ' ...
        'sigma_e,s(z) rather than through the dispersion nu, so the CONDITIONAL ' ...
        'variance is Var(Y | mu, sigma) = sigma_e,s(z)^2 exactly. This is a ' ...
        'DIFFERENT ESTIMAND from the log-nu parameterization (gammascale=1); ' ...
        'results from the two are not comparable. Within the Gamma family this design ' ...
        'is available only under this parameterization; the Gaussian family ' ...
        'supports the same design independently.'];
    lines{end+1,1} = ['Gamma subject-level dynamic difference: each ' ...
        'participant''s coefficient is evaluated at THEIR OWN dimension value ' ...
        'and conditioned on THEIR OWN residual-SD effects for the two events, ' ...
        'so two participants at the same dimension value can differ. The ' ...
        'between-person and trial components are POPULATION quantities ' ...
        'evaluated at that participant''s dimension value but NOT at their own ' ...
        'amplitude: a participant does not have their own between-person ' ...
        'variance.'];
    lines{end+1,1} = ['Gamma subject-level residual (location-scale, POOLED): ' ...
        'each participant''s per-event error is the person-by-trial term of ' ...
        'the log-linked mean surface (a population quantity at that ' ...
        'participant''s dimension value) plus their OWN conditional variance ' ...
        'sigma_e,s(z)^2 - restoring the combined residual Rast & Clayson (in ' ...
        'press, p. 4) define at the population level, instantiated per ' ...
        'participant the way the owner''s reference implementation, the ' ...
        'population curve and the concurrent designs all do. The conditional ' ...
        'term carries no ' ...
        'trial-averaging factor - sigma has no trial index to average over - ' ...
        'and the whole pooled quantity is a SINGLE-TRIAL error variance, ' ...
        'divided by each participant''s own per-event trial count.'];
    lines{end+1,1} = ['Gamma subject-level dynamic difference residual ' ...
        '(non-concurrent): the conditional residual covariance between the two ' ...
        'events is set to zero because the events are treated as not measured ' ...
        'together. Correlating the person scale effects ' ...
        'across events correlates the residual VARIANCES, not the residuals ' ...
        'themselves. The difference residual is therefore sigma^2_Delta,s(z) = ' ...
        'sigma^2_1,s(z) + sigma^2_2,s(z).'];
    lines{end+1,1} = ['Per-participant points and the population curve remain ' ...
        'DIFFERENT estimands, so the vertical gap between a point and the ' ...
        'curve is NOT estimation error and is NOT one-signed. Both carry the ' ...
        'same person-by-trial mean-surface term, but the curve marginalizes ' ...
        'the conditional variance over the population of person residual-SD ' ...
        'effects and divides by a reference per-event n'' (the median unless ' ...
        'overridden), while each participant uses their OWN residual-SD ' ...
        'effects and their OWN per-event trial counts. A participant whose ' ...
        'own residual-SD effect exceeds the population value, or whose trial ' ...
        'counts fall below the reference n'', can and routinely will sit ' ...
        'BELOW the curve. Do not read a point below the curve as a problem, ' ...
        'and do not read the curve as an average of the points.'];
    lines{end+1,1} = ['Gamma coefficient of variation (location-scale): CV is ' ...
        'DERIVED here, CV(Y | mu, sigma) = sigma(z)/mu(z), rather than being a ' ...
        'modeled constant as under log-nu (CV = sqrt(2/nu)). It therefore ' ...
        'varies across the mean surface and across z.'];
    return;
end
%DYNAMIC DIFFERENCE (analysis 12) next, and it MUST sit above the empty-g return
%below. Case 12 populates none of the three slots that return a non-empty g -- its
%gamma init block creates sd_id/cor_id/cor_i, not pop_lognu/gro_sds/chol_corrmat --
%so g is empty, the function returns, and a branch placed further down would be
%dead code. It therefore emitted NO dispersion caveat at all, which is the wrong
%way round: this is the one dynamic design where the exp(2*alpha(z)) cancellation
%demonstrably BREAKS (asymmetric event mean slopes move the surface with
%b_nu_dim = 0; see development traceability table, row GAMMA-DIFF-DYNREL),
%while analyses 11/14, where it provably holds, did get one.
%Keyed on an EXACT analysis match, never startsWith/contains: 'ic_diff_dynrel'
%is a strict prefix of ic_diff_dynrel_sserrvar / _trt / _rescor / _rho, so a prefix
%test would fire on cases 13/15/16 and every concurrent variant. Keying on
%REL.out.b_nu_dim instead would be wrong for the same reason in the other
%direction: the remaining-gamma-models spec defines b_nu_dim for case 15 too.
if local_gamma_is_analysis(rel,'ic_diff_dynrel') ...
        && local_has(rel,{'out','b_sigma_dim'})
    %LOCATION-SCALE case 12 (gammascale = 2). This MUST be tested before the
    %log-nu branch below: both parameterizations tag REL.analysis =
    %'ic_diff_dynrel', so the exact-match test alone does not separate them and a
    %location-scale run would otherwise be handed the log-nu caveat, which talks
    %about b_nu_dim and mean-coupling - neither of which exists in this model.
    %
    %Keyed on b_sigma_dim, which within the gamma family is created ONLY by the
    %case-12 location-scale init branch. It cannot collide with the Gaussian
    %case-12 slot of the same name: the caller reaches this function only when
    %REL.family is 'gamma'. The four-field dynrel LS gate used elsewhere
    %(pop_sdlog/b_sigma/gro_sds/chol_corrmat) does NOT fire here, because case 12
    %stores sd_id/cor_id instead of gro_sds/chol_corrmat - hence a new branch
    %rather than a widened one.
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each event''s residual is modeled directly as ' ...
        'sigma_e(z) rather than through the dispersion nu, so the CONDITIONAL ' ...
        'variance is Var(Y | mu, sigma) = sigma_e(z)^2 exactly and no longer ' ...
        'moves with the amplitude. This is a DIFFERENT ESTIMAND from the ' ...
        'log-nu parameterization (gammascale=1); results from the two are not ' ...
        'comparable.'];
    lines{end+1,1} = ['Gamma residual component (location-scale): the REPORTED ' ...
        'residual sigma^2_pi,e(z) CAN vary with z even when b_sigma_dim = 0. ' ...
        'It confounds the person x trial interaction of the log-linked mean ' ...
        'surface, which scales as exp(2*alpha(z)), with the conditional ' ...
        'variance, which does not - so a nonzero mean slope b_dim moves it ' ...
        'whenever both the person and trial log-SDs are nonzero. What this ' ...
        'parameterization decouples from the mean is the conditional part: the ' ...
        'piece representing measurement error rather than mean-surface curvature.'];
    lines{end+1,1} = ['Gamma dynamic difference (location-scale): the ' ...
        'conditional coefficient can move through (a) the absolute ' ...
        'residual-SD dimension slopes b_sigma_dim, (b) asymmetry between the ' ...
        'events'' log-mean slopes b_dim, and (c) the resulting change in the ' ...
        'observed-scale signal contrast and cross-event covariance. A ' ...
        'mean-only asymmetry moves the surface even at b_sigma_dim = 0, ' ...
        'exactly as under log-nu. What DOES differ: b_sigma_dim is a pure ' ...
        'residual-SD slope, so a dimension effect carried by it IS ' ...
        'attributable to precision - unlike b_nu_dim, which blends amplitude ' ...
        'with precision. Report b_dim and b_sigma_dim together.'];
    lines{end+1,1} = ['Gamma dynamic difference residual (non-concurrent): ' ...
        'the error covariance between the two events is set to zero because the events ' ...
        'are treated as not measured together. Correlating the person scale effects ' ...
        'across events correlates the residual VARIANCES, not the residuals, ' ...
        'so the difference residual is sigma^2_Delta(z) = sigma^2_1(z) + ' ...
        'sigma^2_2(z). The covariance that the log link gives the person-by-trial ' ...
        'part of the error belongs to this error covariance too.'];
    lines{end+1,1} = ['Gamma coefficient of variation (location-scale): CV is ' ...
        'DERIVED here, CV(Y | mu, sigma) = sigma(z)/mu(z), rather than being a ' ...
        'modeled constant as under log-nu (CV = sqrt(2/nu)). It therefore ' ...
        'varies across the mean surface and across z.'];
    return;
end
if local_gamma_is_analysis(rel,'ic_diff_dynrel')
    lines{end+1,1} = ['Gamma dynamic difference: the observed-score residual is ' ...
        'mean-coupled (Var = 2*mu(z)^2/nu(z) per event) and the two events scale ' ...
        'ASYMMETRICALLY, so the exp(2*alpha(z)) cancellation that holds for the ' ...
        'single-event dynamic designs does NOT hold here. The conditional ' ...
        'coefficient can move through (a) the log-nu dimension slope b_nu_dim, ' ...
        '(b) asymmetry between the events'' log-mean slopes b_dim, and (c) the ' ...
        'resulting change in the observed-scale signal contrast and cross-event ' ...
        'covariance. A mean-only asymmetry moves the surface even at b_nu_dim = 0. ' ...
        'Report b_dim and b_nu_dim together; a dimension effect on reliability ' ...
        'here is NOT attributable to precision alone.'];
    lines{end+1,1} = local_gamma_cv_line();
    return;
end
if local_has(rel,{'out','gamma'}) && isstruct(rel.out.gamma) ...
        && isfield(rel.out.gamma,'s_v') && isfield(rel.out.gamma,'disp_factor')
    g = rel.out.gamma;
elseif local_has(rel,{'out','gamma_disp'}) && isstruct(rel.out.gamma_disp) ...
        && isfield(rel.out.gamma_disp,'s_v') && isfield(rel.out.gamma_disp,'disp_factor')
    g = rel.out.gamma_disp;
else
    g = local_dynrel_gamma_disp(rel);   % [] unless the dynrel gamma layout is present
end
if isempty(g)
    return;
end
%GLOBAL fixed dispersion (dispersion=2): the fitted model has ONE nu per event and no
%person log-nu parameter at all, so s_v / cov_pv / disp_factor are STRUCTURAL
%constants the extractor supplies for layout compatibility, not posterior summaries.
%Reporting them through the estimated-dispersion lines below would state "person
%log-nu SD: median 0.000" and "F: median 1.000", which reads as an empirical finding
%of homogeneous dispersion. Say what was actually fit instead.
if isfield(g,'is_global_nu') && g.is_global_nu
    lines{end+1,1} = ['Gamma dispersion: GLOBAL (fixed) nu per event - one dispersion ' ...
        'estimated per event and held constant across persons. There is no person ' ...
        'log-nu parameter in this model, so no s_v / mean-dispersion correlation is ' ...
        'estimated and the marginal residual correction is F = 1 by construction ' ...
        '(the population-nu plug-in), not as an empirical result.'];
else
    sv = median(g.s_v(:));
    F  = median(g.disp_factor(:));
    lines{end+1,1} = sprintf('Gamma dispersion (person log-nu SD, s_v): median %.3f', sv);
    if isfield(g,'rho_pv') && ~isempty(g.rho_pv)
        lines{end+1,1} = sprintf('Gamma mean-dispersion correlation: median %.3f', ...
            median(g.rho_pv(:)));
    end
    lines{end+1,1} = sprintf(['Marginal residual correction factor ' ...
        'F = exp(0.5*s_v^2 - 2*cov): median %.3f (F = 1 is the population-nu plug-in)'], F);
    lines = [lines; local_last_fit_line(rel)];
end
%is_dynrel is set only by local_dynrel_gamma_disp below, i.e. the NON-difference
%dynamic designs (analyses 11 and 14), which carry a single event. This line used
%to tell users a dimension effect "blends mean-level and dispersion effects".
%That is wrong for exactly these designs: under the log link every observed-scale
%component carries the same exp(2*alpha(z)) factor (psyrat_gamma_varcomps :96,
%:99, :114, :123), so a mean-level slope scales numerator and denominator alike
%and cancels in the ratio. Checked numerically against the production surface
%calculators: at b_nu = 0 a mean slope leaves the one-facet G/D/ICC invariant to
%~1e-15 and the two-facet CES to ~1e-15, while the residual itself moves by
%nearly a factor of two. Only the DISPERSION slope moves the coefficient here,
%because nu(z) enters the residual alone. Do not restore the old wording; the
%blend claim IS correct for the two-event difference designs below, where the
%events scale asymmetrically and the cancellation breaks.
if isfield(g,'is_dynrel') && g.is_dynrel
    lines{end+1,1} = ['Gamma dynamic reliability: every observed-score component ' ...
        'varies with z and the residual is mean-coupled (Var = 2*mu(z)^2/nu(z)), ' ...
        'but they share a common exp(2*alpha(z)) factor, so a mean-level dimension ' ...
        'effect scales them together and cancels in the coefficient. The conditional ' ...
        'coefficient moves with the RELATIVE-dispersion (log-nu) slope; report the ' ...
        'b_nu / s_v posteriors (the dispersion side is weakly identified at low ' ...
        'trial counts).'];
    %Ruling 8 (2026-08-04): b_nu is a RELATIVE-dispersion slope, and saying only
    %"the dispersion slope moves the coefficient" invites the absolute-precision
    %reading this parameterization does not support. Give the sign and the factor.
    lines{end+1,1} = ['Gamma dynamic reliability, interpreting b_nu: it is a slope ' ...
        'on log-nu, i.e. on RELATIVE dispersion, so the implied log-CV slope is ' ...
        '-b_nu/2 and a POSITIVE b_nu means DECREASING relative error. It is not a ' ...
        'statement about absolute residual SD: the log residual-SD slope is ' ...
        'b_sigma = b - b_nu/2, which includes the log-mean slope b, so -b_nu/2 and ' ...
        'b_sigma differ by exactly b. For an absolute-precision estimand refit with ' ...
        '''gammascale'',2.'];
    %Subject-level pooled-residual disclosure, analysis 26 (S20, the log-nu
    %counterpart of the S17-FIX line in the location-scale branch) and, since
    %the Q8 ruling (2026-09-13), analysis 27 with its own pooled term - the
    %highest-order person x occasion x trial mean remainder - keyed on the
    %result's gamma_target stamp (an unstamped 27 result is legacy).
    if local_gamma_is_analysis(rel,'ic_dynrel_sserrvar')
        lines{end+1,1} = ['Gamma subject-level residual (log-nu, POOLED): each ' ...
            'participant''s error is the person-by-trial term of the log-linked ' ...
            'mean surface at their own dimension value (a POPULATION quantity - ' ...
            'the same term the population curve carries) plus their own ' ...
            'conditional variance 2*mu_s(z)^2/nu_s(z), evaluated at their own ' ...
            'log-mean and log-nu effects. The participant''s own amplitude enters ' ...
            'through the conditional part only; the pooled term does not depend ' ...
            'on the participant. The curve and the per-participant points remain ' ...
            'different estimands, so points fall on both sides of the curve; ' ...
            'the typical-person companion surface (both person effects zero) ' ...
            'is the reference an equal-count zero-effect participant sits on.'];
    elseif local_gamma_is_analysis(rel,'ic_dynrel_sserrvar_trt')
        lines = [lines; local_gamma_trt_subject_scheme_lines(rel,'log-nu')];
    end
elseif isfield(g,'is_diff_sserr') && g.is_diff_sserr
    lines{end+1,1} = ['Gamma subject-level difference: the observed-score residual is ' ...
        'mean-coupled (Var = 2*mu^2/nu per event, per subject), so an event/condition ' ...
        'effect on the difference blends mean-level and dispersion (log-nu) effects; ' ...
        'report the s_v posterior (the dispersion side is weakly identified at low ' ...
        'trial counts).'];
    lines{end+1,1} = ['Gamma subject-level difference residual (log-nu, POOLED): ' ...
        'each participant''s per-event error is the per-event person-by-trial ' ...
        'term of the log-linked mean surface (a POPULATION quantity - the same ' ...
        'term the group residual carries) plus their own conditional variance ' ...
        '2*mu_e,s^2/nu_e,s at their own per-event log-mean and log-nu effects ' ...
        '(S20). The difference residual then follows the design''s ' ...
        'residual-covariance treatment: zero cross-covariance when the events ' ...
        'are non-concurrent, the Monte-Carlo copula cross-covariance when they ' ...
        'are concurrent. The covariance between the events'' person-by-trial ' ...
        'terms belongs to the error covariance too, so it is zero for ' ...
        'non-concurrent events. For concurrent events this version leaves it ' ...
        'out: omitting a positive one lowers the difference coefficient, ' ...
        'omitting a negative one raises it.'];
%STATIC designs, added 2026-08-04 (S16). These populate g, so the dispersion
%numbers above were already printed for them, but neither is_dynrel nor
%is_diff_sserr is set, so they fell out of this chain with NO mean-coupling
%caveat -- and 6/25 are where the measured effect is largest.
%DELIBERATELY keyed on the analysis label rather than added as a blanket else:
%analyses 1-4 ('ic') and 5 ('trt') are SINGLE-MEAN designs where the
%exp(2*alpha) cancellation genuinely holds (a stratum coefficient is a function
%of s_p, s_i, nu and n only), so a caveat there would be false and alarming.
%The split below is not cosmetic -- the two families fail differently. Static
%DIFFERENCES break through the event/cell mean CONTRAST; SUBJECT-LEVEL designs
%break through the participant's own log-mean, which the population numerator
%does not carry.
elseif local_gamma_is_analysis(rel,{'ic_diff','trt_diff','ic_dodiff'})
    lines{end+1,1} = ['Gamma difference score: the observed-score residual is ' ...
        'mean-coupled (Var = 2*mu^2/nu per event/cell), so the event with the ' ...
        'larger mean is FORCED to carry proportionally larger absolute error ' ...
        'variance. A shift common to every event cancels out of the coefficient, ' ...
        'but the event CONTRAST does not -- so the reported difference-score ' ...
        'coefficient is partly determined by the condition effect being measured. ' ...
        'The per-event log-nu contrast describes RELATIVE dispersion, not absolute ' ...
        'precision. Report the per-event log-nu posteriors alongside the ' ...
        'coefficient.'];
    lines{end+1,1} = local_gamma_cv_line();
elseif local_gamma_is_analysis(rel,{'ic_sserrvar','trt_sserrvar'})
    lines{end+1,1} = ['Gamma subject-level reliability: each participant''s residual ' ...
        'is mean-coupled and evaluated at that participant''s OWN log-mean ' ...
        '(Var = 2*mu^2/nu), while the reliability numerator is a population ' ...
        'quantity. The grand mean therefore cancels but the participant''s own ' ...
        'amplitude does NOT: at equal log-nu, a higher-amplitude participant ' ...
        'receives a lower coefficient. The person log-nu prior shrinks toward ' ...
        'constant CV, where the Gaussian subject-level model shrinks toward ' ...
        'constant absolute SD. Report the s_v posterior, and treat participant ' ...
        'rankings and any dependability-based screening as partly amplitude-driven.'];
    %Pooled-residual disclosure: analysis 6 (S20) pools the person x trial
    %term; analysis 25 reports person x trial and person x occasion as their
    %own components and, since the Q8 ruling (2026-09-13), pools the
    %highest-order person x occasion x trial mean remainder R - keyed on the
    %result's gamma_target stamp, so an unstamped 25 result is disclosed as
    %the observation-only encoding it was produced under.
    if local_gamma_is_analysis(rel,'ic_sserrvar')
        lines{end+1,1} = ['Gamma subject-level residual (log-nu, POOLED): each ' ...
            'participant''s error is the person-by-trial term of the log-linked ' ...
            'mean surface (a POPULATION quantity - the same term the group ' ...
            'residual carries) plus their own conditional variance 2*mu_s^2/nu_s ' ...
            'at their own log-mean and log-nu effects. The amplitude statement ' ...
            'above concerns the conditional part; the pooled term does not ' ...
            'depend on the participant.'];
    elseif local_gamma_is_analysis(rel,'trt_sserrvar')
        lines = [lines; local_gamma_trt_subject_scheme_lines(rel,'log-nu')];
    end
    lines{end+1,1} = local_gamma_cv_line();
end
%The copula caveat is INDEPENDENT of the group-vs-subject-level split, so it must
%be its own test rather than a branch of the chain above: the CONCURRENT
%subject-level difference (analysis 8, diffrescor=2) sets BOTH is_diff_sserr and
%is_diff_copula (psyrat_gamma_extract_diff_copula_sserr inherits gamma_disp from
%the group copula extractor and then adds is_diff_sserr), so as an elseif this
%line was unreachable for the one design whose residual really is MC-projected.
if isfield(g,'is_diff_copula') && g.is_diff_copula
    copula_line = ['Gamma concurrent difference (Gaussian copula): the ' ...
        'observed-score residuals of the two concurrently measured events are coupled ' ...
        'by a Gaussian copula (residual correlation rho_e), and the log link makes ' ...
        'their observed residual cross-covariance nonzero even at rho_e = 0 (a ' ...
        'mean-surface interaction), so it is not rho_e*sigma1*sigma2 and has no closed ' ...
        'form - it is recovered by Monte-Carlo projection; report the residual ' ...
        'correlation (rescor) posterior'];
    %Under GLOBAL nu there is no s_v to report alongside rescor, so do not ask for it.
    if isfield(g,'is_global_nu') && g.is_global_nu
        copula_line = [copula_line '.'];
    else
        copula_line = [copula_line ' alongside s_v (the dispersion side is weakly ' ...
            'identified at low trial counts).'];
    end
    lines{end+1,1} = copula_line;
    lines = [lines; local_pair_simulation_line(rel)];
    %S11 experimental-status label. The two copula parameterizations are NOT
    %interchangeable in how well they sample, and nothing else in an exported table
    %names which one produced the number, so key the label off the RESOLVED dispersion
    %the estimator stamped onto rel (psyrat_computevarcomp REL.dispersion, the same
    %value the run-config sidecar records as cfg.design.dispersion). It MUST stay
    %inside this is_diff_copula branch: REL.dispersion is stamped on EVERY run,
    %defaulting to 1 outside the group-level concurrent gamma difference, so keying on
    %it alone would put an "experimental" label on every Gaussian run and on every
    %gamma design where the option is meaningless. Same emit-only-when-applicable
    %gating as the reltype-gated coefficient line above.
    lines{end+1,1} = local_copula_dispersion_line(rel, g);
end
end

function lines = local_last_fit_line(rel)
%One line that names the fit behind the dispersion values printed before it, when
%the result has more than one (G218). The engine overwrites these values at each
%fit, so the last one is stored. Static designs only: the dynamic ones pool all
%strata.
lines = {};
if ~local_gamma_is_analysis(rel,{'trt','ic_sserrvar','ic_diff','ic_diff_sserrvar', ...
        'ic_dodiff','trt_diff','trt_sserrvar'})
    return;
end
names = {};
if local_has(rel,{'out','glabels'}), names = rel.out.glabels;
elseif local_has(rel,{'out','labels'}), names = rel.out.labels;
end
names = cellstr(string(names));
if numel(names) > 1
    lines{1,1} = sprintf(['The dispersion values above come from the last of %d separate fits ' ...
        '(%s); the values of the others are not stored.'],numel(names),strrep(names{end},'_;_',' '));
end
end

function lines = local_pair_simulation_line(rel)
%What stands behind the intervals of the paired gamma difference scores, analyses
%7, 8 and 10 (G188). Each posterior draw is converted by simulation, and that
%error is part of the interval. The sizes are those of the four extractors
%(psyrat_gamma_extract_diff_copula and its siblings); TestHeadlessReport compares
%this text with their code.
lines = {};
occasions = ''; draws = 1000; pairs = '';
if local_gamma_is_analysis(rel,'trt_diff')
    occasions = ' by 8 occasions'; draws = 600;
elseif local_gamma_is_analysis(rel,'ic_diff_sserrvar')
    pairs = ', and with 1000 simulated pairs of scores for the residual covariance';
elseif ~local_gamma_is_analysis(rel,'ic_diff')
    return;
end
lines{1,1} = sprintf(['Simulation behind the intervals: each posterior draw was converted with ' ...
    'one simulation of 150 simulated participants by 40 trials%s%s. Its error is part of the ' ...
    'reported interval and usually widens it. PsyRAT converts at most %d posterior draws, ' ...
    'whatever the number saved.'],occasions,pairs,draws);
end

function lines = local_modular_cut_lines(rel)
%Disclosure lines for the MODULAR CUT-COPULA designs (today analyses 19/20,
%family = 'gamma'; keyed on the stage output itself so future designs built on
%the stage inherit the disclosure): what kind of posterior produced the
%numbers, the location-scale estimand statement, and the stage-2 diagnostic
%flag counts. Four lines when a stage output is present, empty otherwise, per
%the emit-only-when-applicable convention every other branch in this file
%follows (existing output stays byte-identical for every other run).
%
%Why this discloses at all: the two-stage CUT posterior fits the gamma margins
%with no copula term, then estimates the copula correlation rho_e conditionally
%on each retained marginal draw. There is no feedback from stage 2 to stage 1,
%so the reported intervals are NOT full joint-posterior credible intervals, and
%rho_e is known to attenuate at moderate designs. A methods section written
%from output that omits this would misdescribe the model.
%
%The framework token is read from the archived stage labels, never restated
%here: psyrat_gamma_cut_copula_stage is the single source of truth for the
%strings, and a change there must flow through rather than silently diverge.
%Best-effort like every other branch: a stored result missing the fields emits
%what it can and never errors.
lines = cell(0,1);
%Keyed on the PRESENCE of out.copula - the field only the cut-copula stage arms
%write (verified: four sites, all in the 19/20 gamma arms) - rather than on
%exact analysis strings. The field is the exact invariant, and string-keying
%had a concrete future failure: a design later built on the same stage (the
%barred 21/22) would carry cut-posterior intervals with the disclosure
%silently absent (2026-08-11 code review). The exact-match doctrine elsewhere
%in this file guards against PREFIX matching the wrong design; a
%presence-of-output test cannot mismatch that way.
if ~local_has(rel,{'out','copula'}) || isempty(rel.out.copula) ...
        || ~iscell(rel.out.copula)
    return;
end
%The labels are run-constants written identically into every stratum's stage
%output; psyrat_copula_labels (shared with psyrat_dynrel_summary, so the two
%carriers cannot drift) takes the first stratum that carries them.
labels = psyrat_copula_labels(rel.out.copula);
if ~isempty(labels)
    framework = char(labels.inference_framework);
else
    %labels absent (pre-release stored result): still disclose the estimator
    %class, which is determined by the stage output's presence alone.
    framework = 'modular cut two-stage (gamma margins + Gaussian copula)';
end
lines{end+1,1} = sprintf(['Estimation framework: %s - a modular CUT '...
    'posterior: gamma margins fitted with no copula feedback, and the copula '...
    'residual correlation rho_e estimated conditionally on the retained '...
    'margin draws. Not a full joint Bayesian posterior; intervals do not '...
    'propagate copula-stage uncertainty into the margins.'], framework);
%The location-scale estimand statement every other gamma LS design (analyses
%12/13) emits; without it a reader comparing a 13 export with a 19 export
%cannot tell the two residual estimands have the same standing (2026-08-11
%code review). These designs are gammascale=2 by construction (the resolution
%forces it and rejects an explicit 1), so no gammascale check is needed here.
lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
    'residual SD). Each participant''s residual is modeled directly as ' ...
    'sigma_e,s(z) rather than through the dispersion nu, so the CONDITIONAL ' ...
    'variance is Var(Y | mu, sigma) = sigma_e,s(z)^2 exactly. This is a ' ...
    'DIFFERENT ESTIMAND from the log-nu parameterization (gammascale=1); ' ...
    'results from the two are not comparable. Within the Gamma family this ' ...
    'design is available only under this parameterization; the Gaussian ' ...
    'family supports the same design independently.'];
%Aggregate the stage-2 diagnostic flags across strata via the shared counter.
%The affirmative "none flagged" is earned ONLY when every stratum was
%summarizable with both flag fields present: a skipped stratum or a missing
%flag field previously still printed the all-clear, rendering absence of
%evidence as evidence of absence (2026-08-11 code review). invalidity =
%numerical trouble (excessive PIT clipping or copula posterior mass at the rho
%support bound); calibration = descriptive PIT mean/SD departure. Neither
%blocks computation (diagnose-not-hide, per the stage contract).
ndraws = 0; ninv = 0; ncal = 0; counted = false; complete = true;
for c = 1:numel(rel.out.copula)
    f = psyrat_copula_flag_counts(rel.out.copula{c});
    counted = counted || f.recorded;
    complete = complete && f.recorded && f.flags_complete;
    ndraws = ndraws + f.n_draws;
    ninv = ninv + f.n_invalid;
    ncal = ncal + f.n_calibration;
end
if counted
    limit = '';
    if isfield(rel.out.copula{1},'settings') && isfield(rel.out.copula{1}.settings,'max_draws')
        limit = sprintf(' (at most %d of each fit, whatever the number saved)', ...
            rel.out.copula{1}.settings.max_draws);
    end
    fits = numel(rel.out.copula);
    lines{end+1,1} = sprintf('Posterior draws used: %d in %d fit%s%s',ndraws,fits, ...
        repmat('s',1,fits > 1),limit);
    if ~complete
        lines{end+1,1} = sprintf(['Copula stage-2 diagnostics: not fully '...
            'recorded by this stored result - %d invalid and %d '...
            'calibration-flagged among the %d summarizable retained draws; '...
            'unrecorded strata or flag fields are not counted.'], ...
            ninv, ncal, ndraws);
    elseif ninv == 0 && ncal == 0
        lines{end+1,1} = sprintf(['Copula stage-2 diagnostics: none of %d '...
            'retained draws flagged (numerical invalidity or PIT '...
            'calibration).'], ndraws);
    else
        lines{end+1,1} = sprintf(['Copula stage-2 diagnostics: %d of %d '...
            'retained draws flagged numerically invalid, %d flagged for PIT '...
            'calibration; estimates are reported, not blocked - inspect the '...
            'summary copula_flags.'], ninv, ndraws, ncal);
    end
end
end

function lines = local_gamma_ssrho_lines(rel)
%Disclosure lines of a Gamma analysis 21 result (rel.out.ssrho). The words
%come from psyrat_gamma_ssrho_lines, the writer the report and the viewer
%also use. Empty for every other run. Best-effort, like every line of this
%function: a stored record that cannot be read is named as such and never
%raises, and it is never described by another design's wording.
lines = cell(0,1);
if ~local_has(rel,{'out','ssrho'})
    return
end
try
    lines = psyrat_gamma_ssrho_lines(rel);
catch
    lines = cell(0,1);
end
if isempty(lines)
    lines = {['Gamma analysis 21: the stored stage record could not be read, so its ' ...
        'specification, stages and evaluated-configuration status cannot be stated.']};
end
end

function lines = local_nonconcurrent_dod_lines(rel)
%Disclosure lines for the person-specific dynamic NONCONCURRENT
%difference-of-differences designs (analyses 28/29, gamma location-scale OR
%Gaussian): what kind of posterior produced the numbers, the counterfactual
%estimand statement, the scale-parameterization statement (family-specific
%wording), and where projection invalidity is recorded. Empty for every other
%run, per the emit-only-when-applicable convention (existing output stays
%byte-identical).
%
%Why this discloses at all: the estimand fixes all six pairwise
%observation-level residual covariances to exactly zero - the four
%constituents are TREATED as not measured together whether or not they
%were. A methods section written from output that omits this would present a
%counterfactual sensitivity estimand as the reliability of concurrent
%measurements.
%
%Keyed on the PRESENCE of out.dod_labels - the field only the 28/29 arms
%write - through the shared reader psyrat_dod_labels (also the summary
%carrier's reader, so the two cannot drift). Never keyed on analysis strings,
%for the same reason the modular-cut block is not. NOTE these designs have no
%out.copula, so the modular-cut block correctly stays silent for them; the
%two blocks are mutually exclusive by construction.
lines = cell(0,1);
labels = [];
if local_has(rel,{'out'})
    labels = psyrat_dod_labels(rel.out);
end
isdodstring = isfield(rel,'analysis') && ...
    (strcmp(rel.analysis,'ic_dodiff_dynrel_sserrvar') || ...
    strcmp(rel.analysis,'ic_dodiff_dynrel_sserrvar_trt'));
if isempty(labels)
    if isdodstring
        %DEGRADED MODE (labels absent on a damaged/pre-release stored
        %result): still disclose the estimand, keyed on the two EXACT
        %analysis strings (exact-match per this file's doctrine; the
        %presence-keyed path above remains primary). The copula block has
        %the same belt-and-braces arrangement.
        lines{end+1,1} = ['NONCONCURRENT COUNTERFACTUAL ESTIMAND '...
            '(disclosure labels missing from this stored result): the four '...
            'difference-of-differences constituents are treated as not '...
            'measured together, so all six error covariances between them '...
            'are zero. Must not be reported as concurrent reliability.'];
    end
    return;
end
%the family noun in the framework sentence follows the stamp; the quoted
%framework token (written by the engine's case arm per family) is the
%machine-readable authority and the noun must agree with it
famnoun = 'Gaussian';   %absence/empty == Gaussian, this file's doctrine
if isfield(rel,'family') && ...
        strcmpi(strtrim(char(string(rel.family))),'gamma')
    famnoun = 'Gamma';
end
lines{end+1,1} = sprintf(['Estimation framework: %s - the FULL Bayesian '...
    'posterior of four conditionally independent %s margins fitted '...
    'jointly (8-D person block, correlated facet blocks). No dependence '...
    'module exists; this is not a cut posterior.'], ...
    char(labels.inference_framework), famnoun);
%map the cell indices back to the user's event names: every per-cell output
%column says "cell q", and without this line the mapping lives only in the
%user's memory of the configured contrast (pre-merge review, 2026-08-13)
if isfield(rel,'dod_map') && numel(rel.dod_map) == 4
    lines{end+1,1} = sprintf(['DoD cells (constituent order): 1 = %s, '...
        '2 = %s, 3 = %s, 4 = %s; contrast (1 - 2) - (3 - 4).'],...
        char(string(rel.dod_map{1})),char(string(rel.dod_map{2})),...
        char(string(rel.dod_map{3})),char(string(rel.dod_map{4})));
end
loglink = '';
if strcmp(famnoun,'Gamma')
    loglink = ', including the part that the log link adds';
end
lines{end+1,1} = ['NONCONCURRENT COUNTERFACTUAL ESTIMAND: the four '...
    'difference-of-differences constituents are treated as not measured '...
    'together, so all six error covariances between them are zero' loglink ...
    '. Person- and facet-level covariances remain estimated (a different '...
    'level of variation). Those of trial effects pair the constituents'' '...
    'trials in the order of the data rows, so sorting the rows differently '...
    'can change them. These '...
    'results must not be reported as the reliability of physically '...
    'concurrent measurements without making this assumption explicit.'];
%The scale-parameterization statement, family-specific wording: the gamma arm
%contrasts against its log-nu sibling (these designs are gammascale=2 by
%construction; the resolution forces it and a dedicated guard rejects an
%explicit 1); the Gaussian family has no such sibling, so its line states the
%parameterization without the contrast.
if strcmp(famnoun,'Gamma')
    lines{end+1,1} = ['Gamma scale parameterization: LOCATION-SCALE (log ' ...
        'residual SD). Each participant''s residual is modeled directly as ' ...
        'sigma_e,s(z) rather than through the dispersion nu, so the CONDITIONAL ' ...
        'variance is Var(Y | mu, sigma) = sigma_e,s(z)^2 exactly. This is a ' ...
        'DIFFERENT ESTIMAND from the log-nu parameterization (gammascale=1); ' ...
        'results from the two are not comparable.'];
else
    lines{end+1,1} = ['Scale parameterization: person-specific log ' ...
        'residual SD. Each participant''s residual is modeled directly as ' ...
        'sigma_e,s(z), so the conditional variance is ' ...
        'Var(Y | mu, sigma) = sigma_e,s(z)^2 exactly.'];
end
%Projection invalidity (a materially negative signed composite, or a
%coefficient outside [0,1]) is a property of the STAGE-3 projection at the
%chosen D-study counts, not of the stored fit, so no count is claimed here -
%unlike the copula stage flags, which are archived per draw at estimation
%time. Point to where the counts live instead.
lines{end+1,1} = ['Signed-projection validity: composites are reported '...
    'unrepaired (record-never-repair); draws whose signed composite is '...
    'materially negative or whose coefficient leaves [0,1] are counted at '...
    'summary time in summary.strata(s).dod_flags and per participant in '...
    'the invalid_frac columns of the per-participant table.'];
end

function s = local_copula_dispersion_line(rel, g)
%Parameterization + experimental-status label for the Gaussian-copula concurrent
%gamma difference designs (audit finding S11). Called only from inside the
%is_diff_copula branch, so the design is already known to be one of that family;
%this function only names WHICH of the two structurally different models ran and
%what is known about its sampling behavior.
%
%Wording constraints, taken from S11 and its 2026-07-31 scope narrowing:
%  - label the PARAMETERIZATION, not the family. "The copula family is unvalidated"
%    is explicitly wrong now: global fixed dispersion is merged and is the
%    group-level default for analyses 7/10.
%  - do NOT say the design is wrong or the estimates invalid. The claim is about
%    sampling geometry and what has been checked here, not about the estimand.
%  - the R-hat ~2.5 / ESS ~2 figure is ONE live case-8 fit, so report it as one fit
%    and point the reader at this run's own diagnostics.
%  - do not let the global-nu evidence read as a convergence guarantee: S11 says its
%    live check "establishes tractability, not robustness" - one simulated dataset,
%    one settings choice, and the earlier two-facet program still had divergent
%    transitions.
%
%An absent/empty rel.dispersion (a file saved before the field existed) yields the
%"not recorded" line rather than an error, per the best-effort contract in the header.
%A value other than 1 or 2 cannot reach here through the pipeline (psyrat_computevarcomp
%rejects it at input), so it falls into the same not-recorded branch.
%
%Analysis 10 has had two programs. Since version 0.1.2-beta it is sampled in cell
%coordinates (psyrat_gamma_trt_cellcoord), and the sentences about the funnel and about
%divergent transitions in the two-facet check no longer describe it. The program stored
%with the result decides which text applies, so an older saved result keeps its own.
%Among the programs of analysis 10 only those hold the variable coordinate_log_density.
d = [];
if isfield(rel,'dispersion') && ~isempty(rel.dispersion) && isnumeric(rel.dispersion)
    d = rel.dispersion(1);
end

if local_programs_contain(rel,'trt_diff','coordinate_log_density') && (isequal(d,1) || isequal(d,2))
    if d == 2
        s = ['Gamma copula dispersion parameterization: GLOBAL fixed nu per event ' ...
            '(dispersion = 2), the group-level default. There is no person log-nu ' ...
            'parameter. '];
    else
        s = ['Gamma copula dispersion parameterization: PER-PERSON log-nu ' ...
            '(dispersion = 1) - EXPERIMENTAL. A participant whose scores are nearly ' ...
            'identical can keep the chains from converging. '];
    end
    s = [s 'The test-retest program samples cell totals instead of standardized ' ...
        'effects (new in version 0.1.2-beta). '];
    if d == 2
        s = [s 'In checks on simulated data it returned no divergent transitions, ' ...
            'where the earlier program did. These checks establish tractability, not robustness, and are ' ...
            'not a convergence guarantee for this dataset. '];
    else
        s = [s 'In checks on simulated data without such a participant it returned ' ...
            'no divergent transitions, where the earlier program did. That is not ' ...
            'a convergence guarantee for this dataset. '];
    end
    s = [s 'With three occasions, G and D across occasions were too low on ' ...
        'average in simulated data (manual, Section 15.4). '];
    s = [s 'Judge this run on its own convergence verdict and divergent-transition ' ...
        'count and on the per-parameter R-hat / ESS in the estimation diagnostics.'];
    return
end

if isequal(d, 2)
    s = ['Gamma copula dispersion parameterization: GLOBAL fixed nu per event ' ...
        '(dispersion = 2), the group-level default. There is no person log-nu ' ...
        'parameter, so the per-person funnel geometry is absent. This ' ...
        'parameterization reached max R-hat = 1.000 in the one in-repo check ' ...
        'performed (simulated known-truth data), but that is a single ' ...
        'dataset at a single choice of sampler settings and the earlier two-facet ' ...
        'program still produced divergent transitions, so it establishes tractability, not ' ...
        'robustness, and is not a convergence guarantee for this dataset. Judge ' ...
        'this run on its own convergence verdict and divergent-transition count ' ...
        'and on the per-parameter R-hat / ESS in the estimation diagnostics.'];
elseif isequal(d, 1)
    s = ['Gamma copula dispersion parameterization: PER-PERSON log-nu ' ...
        '(dispersion = 1) - EXPERIMENTAL. The person-level log-nu term gives the ' ...
        'posterior a funnel geometry that is hard for NUTS, and convergence of ' ...
        'this parameterization has NOT been established in this repository: one ' ...
        'in-repo subject-level fit reached R-hat of about 2.5 with ESS of about 2, ' ...
        'and did not improve when the simulated participant and trial counts were ' ...
        'increased. That is one fit rather than a general property of the model, ' ...
        'so judge this run on its own convergence verdict and ' ...
        'divergent-transition count and on the per-parameter R-hat / ESS in the ' ...
        'estimation diagnostics before interpreting these estimates; long warmup ' ...
        'and/or threaded compute may be needed.'];
    if local_programs_contain(rel,{'ic_diff','ic_diff_sserrvar'},'gamma18_normal_score')
        %Analyses 7 and 8 share this program. The fit with R-hat of about 2.5 used
        %the earlier one, which took the slope of the copula term from gamma_cdf.
        s = ['Gamma copula dispersion parameterization: PER-PERSON log-nu ' ...
            '(dispersion = 1) - EXPERIMENTAL. An earlier program for this model used ' ...
            'a wrong slope, and its fits could stall or fail to converge. This result ' ...
            'comes from the corrected program (new in version 0.1.2-beta). In simulated ' ...
            'data with 60 participants and 40 pairs of trials, all 240 of its fits passed ' ...
            'the convergence check. Other sample sizes have been checked much less, so ' ...
            'that is not a convergence guarantee for this dataset. Judge this run on its ' ...
            'own convergence verdict and divergent-transition count and on the ' ...
            'per-parameter R-hat / ESS in the estimation diagnostics before ' ...
            'interpreting these estimates.'];
    end
    if isfield(g,'is_diff_sserr') && g.is_diff_sserr
        s = [s ' Subject-level reliability requires per-person nu (global fixed ' ...
            'dispersion is a group-level estimand), so this design has no ' ...
            'non-experimental alternative parameterization.'];
    end
else
    s = ['Gamma copula dispersion parameterization: not recorded (saved before ' ...
        'this setting was stored), so it cannot be reported here whether the ' ...
        'EXPERIMENTAL per-person log-nu model or the global fixed-nu model ' ...
        'produced this result. Judge this run on its own convergence verdict and ' ...
        'divergent-transition count and on the per-parameter R-hat / ESS in the ' ...
        'estimation diagnostics.'];
end
end

function tf = local_programs_contain(rel, analyses, name)
%True when the result is one of these analyses and every stored Stan program contains
%this name. rel.stan_in holds one cell column of program lines per fitted group.
tf = false;
if ~isfield(rel,'analysis') || ~any(strcmp(rel.analysis,analyses)) || ...
        ~isfield(rel,'stan_in') || ~iscell(rel.stan_in) || isempty(rel.stan_in)
    return
end
programs = rel.stan_in;
if iscellstr(programs); programs = {programs}; end %#ok<ISCLSTR>
tf = all(cellfun(@(p) iscellstr(p) && ...
    any(contains(p,name)),programs)); %#ok<ISCLSTR>
end

function g = local_dynrel_gamma_disp(rel)
%Build the gamma dispersion summary from the DYNAMIC gamma per-stratum layout
%(rel.out.gro_sds{k} = [s_p s_v] draws; rel.out.chol_corrmat{k} = 2x2 Cholesky;
%rel.out.pop_lognu present). s_v / rho_pv / the implied F are pooled across strata
%for a single header summary. Returns [] when the layout is absent (so the caller
%falls through to no lines for non-dynrel gamma designs).
g = [];
if ~(local_has(rel,{'out','pop_lognu'}) && local_has(rel,{'out','gro_sds'}) ...
        && local_has(rel,{'out','chol_corrmat'}))
    return;
end
gro  = rel.out.gro_sds;
chol = rel.out.chol_corrmat;
if ~iscell(gro) || ~iscell(chol) || isempty(gro)
    return;
end
sv = []; rho = []; cov = [];
for k = 1:numel(gro)
    grok  = cell2mat(gro{k});    % draws x 2 [s_p, s_v]
    cholk = cell2mat(chol{k});   % draws x 2 x 2
    if size(grok,2) < 2
        continue;
    end
    s_p_k = grok(:,1);
    s_v_k = grok(:,2);
    rho_k = cholk(:,2,1);
    sv  = [sv;  s_v_k];             %#ok<AGROW>
    rho = [rho; rho_k];            %#ok<AGROW>
    cov = [cov; rho_k .* s_p_k .* s_v_k]; %#ok<AGROW>
end
if isempty(sv)
    return;
end
g = struct('s_v', sv, 'rho_pv', rho, ...
    'disp_factor', exp(0.5.*sv.^2 - 2.*cov), 'is_dynrel', true);
end

function g = local_dynrel_gamma_ls_disp(rel)
%Build the scale summary from the LOCATION-SCALE dynamic gamma layout
%(gammascale = 2): rel.out.gro_sds{k} = [s_p s_sd] draws, rel.out.chol_corrmat{k}
%= 2x2 Cholesky of the person (mean, log-sigma) correlation, plus pop_sdlog and
%b_sigma. s_sd / rho_p,sigma / the implied F are pooled across strata for a
%single header summary. Returns [] when the layout is absent.
%
%pop_sdlog ALONE is not a sufficient key - the Gaussian dynrel writes it too, as
%does every Gaussian subject-level design. What makes this branch safe is the
%caller's family = 'gamma' gate; b_sigma is required as well so that a future
%gamma design carrying a residual intercept but no dimension slopes cannot be
%mistaken for the dynamic one.
g = [];
if ~(local_has(rel,{'out','pop_sdlog'}) && local_has(rel,{'out','b_sigma'}) ...
        && local_has(rel,{'out','gro_sds'}) && local_has(rel,{'out','chol_corrmat'}))
    return;
end
gro  = rel.out.gro_sds;
chol = rel.out.chol_corrmat;
if ~iscell(gro) || ~iscell(chol) || isempty(gro)
    return;
end
ssd = []; rho = [];
for k = 1:numel(gro)
    grok  = cell2mat(gro{k});    % draws x 2 [s_p, s_sd]
    cholk = cell2mat(chol{k});   % draws x 2 x 2
    if size(grok,2) < 2
        continue;
    end
    ssd = [ssd; grok(:,2)];      %#ok<AGROW>
    rho = [rho; cholk(:,2,1)];   %#ok<AGROW>
end
if isempty(ssd)
    return;
end
%F is the factor by which marginalizing over the person residual-SD population
%inflates the residual relative to the homogeneous plug-in:
%E[sigma_p^2] = exp(2*log sigma) * exp(2*s_sd^2). It plays the same interpretive
%role as the log-nu F but is a different quantity, and is always >= 1 (the log-nu
%F can fall below 1 through the mean-dispersion covariance term, which has no
%counterpart here).
g = struct('s_sd', ssd, 'rho_ps', rho, 'disp_factor', exp(2.*ssd.^2));
end

function label = local_family_label(family)
%Human-readable label for the observation likelihood family. Falls back to the
%raw family name for anything other than the known 'gamma' key, so a future
%family surfaces its name rather than erroring. ASCII "chi-square" keeps the
%line encoding-safe for plain-text CSV headers.
switch lower(family)
    case 'gamma'
        label = ['Gamma / scaled chi-square '...
            '(observed-score-scale variance components)'];
    otherwise
        label = family;
end
end

function lines = local_gamma_twofacet_restriction_lines(rel)
%The RESTRICTED design-maturity line for the gamma two-facet designs (14, 25,
%27), or {} for every other result. The caller has already gated on family =
%'gamma'; this only matches the analysis label EXACTLY (see
%local_gamma_is_analysis for why a prefix test is wrong here). The words live
%in psyrat_gamma_twofacet_restriction, shared with the viewers' on-screen note
%and the Analyze-time notice, so the three surfaces cannot drift.
lines = cell(0,1);
R = psyrat_gamma_twofacet_restriction();
if local_gamma_is_analysis(rel, R.designs)
    lines{end+1,1} = R.header;
end
end

function tf = local_gamma_is_analysis(rel,names)
%True when rel.analysis EXACTLY matches one of the supplied analysis labels.
%
%Exact match is load-bearing and must not be relaxed to startsWith/contains.
%The analysis labels nest as strict prefixes of one another -- 'ic_diff' prefixes
%'ic_diff_dynrel', 'ic_diff_sserrvar' and 'ic_diff_dynrel_sserrvar_trt_rescor';
%'ic_diff_dynrel' prefixes cases 13/15/16 and every concurrent variant -- so a
%prefix test would fire the wrong caveat on a design it does not describe.
%
%Callers are already gated on family = 'gamma' by psyrat_provenance_lines, so
%this does not re-check the family. Accepts a char label or a cellstr of labels.
tf = false;
if ~local_has(rel,{'analysis'})
    return;
end
a = rel.analysis;
if isstring(a)
    a = char(a);
end
if ~ischar(a) || isempty(a)
    return;
end
if ~iscell(names)
    names = {names};
end
for k = 1:numel(names)
    if strcmpi(a,names{k})
        tf = true;
        return;
    end
end
end

function lines = local_gamma_trt_subject_scheme_lines(rel,paramname)
%The per-participant residual scheme of the two-facet gamma subject-level
%designs (static 25, dynamic 27), keyed on the result's explicit gamma_target
%stamp (Q8/PBA-08 owner ruling 2026-09-13, gamma_target_version 2), plus one
%line carrying the explicit target identifiers (surface target, reference
%target, subject target, remainder scheme, parameterization, count source)
%so the static exports and report carry the same contract the dynamic
%summary does. A result WITHOUT the stamp was produced under the earlier
%observation-only scheme; it is disclosed as such and never described as
%pooled - the stamp, not the toolbox version reading the file, decides.
%paramname is 'log-nu' or 'location-scale' and only changes the
%observation-variance wording. Returns a column cell of two lines.
%the marker is judged by the SAME strict validator the summary uses
%(psyrat_gamma_target_validate): 'valid' -> POOLED v2; 'absent' -> LEGACY;
%'invalid' (present but empty, malformed, unsupported version, partial or
%contradictory, or an uninterpretable gammascale) -> an explicit
%uninterpretable-marker disclosure that asserts NO scheme. A best-effort
%header must never print POOLED from a bare version field or LEGACY from a
%version it does not understand.
vv = psyrat_gamma_target_validate(rel);
if strcmp(vv.status,'invalid')
    lines = { ...
        ['Gamma two-facet subject-level residual (' paramname '): the stored ' ...
        'gamma_target marker is INVALID or uninterpretable - ' vv.reason ' No ' ...
        'residual scheme is asserted for this result: it is neither the pooled ' ...
        'version-2 scheme nor a historical unstamped result. Re-run the ' ...
        'versioned migration on the saved result or restore the file before ' ...
        'reporting per-participant coefficients from it.']; ...
        ['Stored-result contract: marker present but invalid (' vv.errid ...
        '); surface_target, reference_target, subject_target, remainder_scheme, ' ...
        'parameterization, count_source and surface_count_source are not ' ...
        'reported from it.']};
    return;
end
stamped = strcmp(vv.status,'valid');
isstatic = local_gamma_is_analysis(rel,'trt_sserrvar');
if strcmp(paramname,'location-scale')
    cpart = ['their own observation variance exp(2*(log sigma + w_s)), which ' ...
        'never touches the mean, so - unlike the log-nu parameterization - the ' ...
        'participant''s own amplitude does NOT enter their coefficient and the ' ...
        'person prior shrinks toward constant absolute SD rather than constant ' ...
        'CV; that observation term carries no trial/occasion averaging factor'];
    pkey = 'ls';
else
    cpart = ['their own conditional observation variance 2*mu_s^2/nu_s at ' ...
        'their own log-mean and log-nu effects (the amplitude statement above ' ...
        'concerns this part; the pooled term does not depend on the participant)'];
    pkey = 'lognu';
end
if stamped
    lines{1,1} = ['Gamma two-facet subject-level residual (' paramname ', POOLED, scheme ' ...
        'population_highest_order_plus_person_observation_v2): each ' ...
        'participant''s error is the population highest-order (person x ' ...
        'occasion x trial) mean remainder of the log-linked mean surface (the ' ...
        'same term the group residual carries; the six population mean ' ...
        'components - person, occasion, trial and the three two-way ' ...
        'interactions - are retained at the population value, and person x ' ...
        'trial and person x occasion stay separate components with their own ' ...
        'divisors) plus ' cpart '. This is a MIXED population/person target: the ' ...
        'mean components are population quantities and the participant''s own ' ...
        'effects enter only the observation variance; it is not a fully ' ...
        'person-conditioned decomposition of the mean surface.'];
    st = rel.out.gamma_target;
    lines{2,1} = local_gamma_identifier_line(st, pkey, isstatic);
else
    lines{1,1} = ['Gamma two-facet subject-level residual (' paramname ', LEGACY ' ...
        'observation-only scheme; this result carries no gamma_target stamp): ' ...
        'each participant''s error is ' cpart ' ALONE. The population ' ...
        'highest-order (person x occasion x trial) mean remainder R that the ' ...
        'group residual carries is OMITTED from it, so these per-participant ' ...
        'coefficients can be larger than under the current pooled scheme (they ' ...
        'coincide when R is zero, so a zero-facet control provides an equality ' ...
        'check), and an ' ...
        'equal-count zero-effect participant need not sit on a reference ' ...
        'surface. The six population mean components are retained as under the ' ...
        'current scheme. Re-encode or re-summarize the saved result through the ' ...
        'versioned migration to obtain the pooled scheme; nothing is ' ...
        'reinterpreted silently.'];
    lines{2,1} = local_gamma_identifier_line([], pkey, isstatic);
end
end

function s = local_gamma_identifier_line(st, pkey, isstatic)
%One machine-readable line with the explicit target identifiers. From the
%stamp when one is present (fields read verbatim; a missing optional field
%prints as not_recorded rather than being invented); for an UNSTAMPED result
%the legacy identifiers its design implies, marked legacy/unstamped so it can
%never be mistaken for a version-2 capture.
%This is the STORED-RESULT contract: what the saved file carries, BEFORE any
%view-time selection (surface target, n' override, explicit legacy scheme).
%The contract actually summarized is printed by psyrat_gamma_target_lines as
%'Active summary contract'; when a dynamic result stored one surface target
%and the user selected the other, or explicitly requested the legacy subject
%scheme on a stamped result, the two lines differ, and both are kept.
if ~isempty(st) && isstruct(st)
    s = sprintf(['Stored-result contract (as saved, before any view-time ' ...
        'override; gamma_target_version %d): surface_target = %s; ' ...
        'reference_target = %s; subject_target = %s; remainder_scheme = %s; ' ...
        'parameterization = %s; count_source = %s; surface_count_source = %s; ' ...
        'analysis = %s'], ...
        local_stamp_num(st,'gamma_target_version'), ...
        local_stamp_str(st,'surface_target'), local_stamp_str(st,'reference_target'), ...
        local_stamp_str(st,'subject_target'), local_stamp_str(st,'remainder_scheme'), ...
        local_stamp_str(st,'parameterization'), local_stamp_str(st,'count_source'), ...
        local_stamp_str(st,'surface_count_source'), local_stamp_str(st,'analysis'));
else
    if isstatic
        sfc = 'not_applicable';
        ref = 'typical_person_zero_person_effects';
        cnt = 'mean_trials_per_occupied_occasion';
        scs = 'not_applicable';
    else
        sfc = 'population_marginal';
        ref = 'not_applicable';
        cnt = 'median_trials_per_occupied_occasion';
        scs = 'default_stratum_median';
    end
    s = sprintf(['Stored-result contract (LEGACY, unstamped - no ' ...
        'gamma_target_version recorded; identifiers implied by the design, ' ...
        'before any view-time override): surface_target = %s; reference_target ' ...
        '= %s; subject_target = ' ...
        'own_observation_variance_with_population_mean_components_at_own_z; ' ...
        'remainder_scheme = legacy_observation_only_v1; parameterization = %s; ' ...
        'count_source = %s; surface_count_source = %s'], sfc, ref, pkey, cnt, scs);
end
end

function v = local_stamp_str(st, f)
if isfield(st,f) && ~isempty(st.(f))
    v = char(string(st.(f)));
else
    v = 'not_recorded';
end
end

function v = local_stamp_num(st, f)
if isfield(st,f) && isnumeric(st.(f)) && isscalar(st.(f))
    v = st.(f);
else
    v = NaN;
end
end

function s = local_gamma_cv_line()
%The constant-CV reading of nu, shared by every log-nu caveat.
%
%Var(Y | mu, nu) = 2*mu^2/nu makes the gamma family a constant
%coefficient-of-variation (proportional-error) model, so nu is the whole error
%model expressed in RELATIVE units rather than a nuisance shape parameter. This
%line exists so that no caveat says "the dispersion contrast" without saying
%which dispersion: users reading "dispersion" as absolute precision is exactly
%the misreading the location-scale option was added to prevent.
%
%Stated as a MODEL PROPERTY, not a defect. The log-nu models are coherent
%constant-CV models; what they do not support is an absolute-precision reading.
s = ['Gamma dispersion, how to read it: Var = 2*mu^2/nu makes this a constant ' ...
    'coefficient-of-variation model, CV = sqrt(2/nu) (= 1/3 at the default ' ...
    'nu = 18). A log-nu contrast is therefore a statement about RELATIVE ' ...
    'dispersion; since log sigma = log mu + 0.5*log(2) - 0.5*log(nu), every ' ...
    'log-nu contrast blends amplitude with absolute residual SD. This is a valid ' ...
    'model, not an error -- it simply does not support an absolute ' ...
    'residual-precision interpretation.'];
end

function g = local_static_gamma_dod_ls_disp(rel)
%Build the dispersion summary for a STATIC four-cell DIFFERENCE-OF-DIFFERENCES
%gamma fit under the location-scale parameterization (analysis 9,
%gammascale = 2). Returns [] for anything else, so the caller falls through to the
%two-event difference branch, then the subject-level LS branch, then the log-nu
%chain.
%
%Keyed on the is_dod stamp PAIRED with is_ls, both set by
%psyrat_gamma_extract_dodiff_ls. Keying on the column count instead would work
%today but would silently mis-route the moment another design gains four scale
%columns; the stamp is the signature, matching the convention the other LS
%branches use.
%
%Returns the per-cell MATRICES unflattened ([draws x 4]), like the two-event
%sibling and unlike the subject-level one. The four cells are what the
%c = [1 -1 -1 1] contrast is built from, so pooling them with (:) would hide
%exactly the quantity this parameterization was chosen to separate.
%
%Deliberately does NOT accept the log-nu field names, for the same fail-closed
%reason as the other two LS branches: an LS extractor that emitted s_v/cov_pv
%"for layout compatibility" would fall through to the log-nu chain, which would
%then print a person log-nu SD and an F = exp(0.5*s_v^2 - 2*cov) correction for a
%model that has no nu at all.
g = [];
if ~local_has(rel,{'out','gamma_disp'})
    return;
end
gd = rel.out.gamma_disp;
if ~isstruct(gd) || ~isfield(gd,'is_ls') || ~isequal(gd.is_ls,true)
    return;
end
if ~isfield(gd,'is_dod') || ~isequal(gd.is_dod,true)
    return;
end
if ~(isfield(gd,'s_sd') && isfield(gd,'rho_ps') && isfield(gd,'disp_factor'))
    return;
end
%Require the four-cell layout the caller indexes by column. A stamped-but-
%malformed struct falls through rather than erroring on gd.s_sd(:,4).
if size(gd.s_sd,2) ~= 4 || size(gd.rho_ps,2) ~= 4 || size(gd.disp_factor,2) ~= 4
    return;
end
g = struct('s_sd', gd.s_sd, 'rho_ps', gd.rho_ps, ...
    'disp_factor', gd.disp_factor);
end

function g = local_static_gamma_diff_ls_disp(rel)
%Build the dispersion summary for a STATIC two-event DIFFERENCE gamma fit under
%the location-scale parameterization (analyses 7 and 8, gammascale = 2). Returns
%[] for anything else, so the caller falls through to the subject-level LS branch
%and then to the log-nu chain.
%
%Keyed on the is_diff stamp PAIRED with is_ls, both set by
%psyrat_gamma_extract_diff_ls. Keying on the column count of s_sd instead would
%work today but would silently mis-route the moment a non-difference design gains
%a second scale column; the stamp is the signature, matching the convention the
%other LS branches use.
%
%Unlike its subject-level sibling this returns the per-event MATRICES unflattened
%([draws x 2]), because the two events are the contrast the design exists to
%estimate. The caller reports each event separately; pooling them with (:) would
%hide exactly the quantity this parameterization was chosen to separate.
%
%Deliberately does NOT accept the log-nu field names, for the same fail-closed
%reason as local_static_gamma_ls_disp: an LS extractor that emitted s_v/cov_pv
%"for layout compatibility" would fall through to the log-nu chain, which would
%then print a person log-nu SD and an F = exp(0.5*s_v^2 - 2*cov) correction for a
%model that has no nu at all.
g = [];
if ~local_has(rel,{'out','gamma_disp'})
    return;
end
gd = rel.out.gamma_disp;
if ~isstruct(gd) || ~isfield(gd,'is_ls') || ~isequal(gd.is_ls,true)
    return;
end
if ~isfield(gd,'is_diff') || ~isequal(gd.is_diff,true)
    return;
end
if ~(isfield(gd,'s_sd') && isfield(gd,'rho_ps') && isfield(gd,'disp_factor'))
    return;
end
%Require the two-event layout the caller indexes by column. A stamped-but-
%malformed struct falls through rather than erroring on gd.s_sd(:,2).
if size(gd.s_sd,2) ~= 2 || size(gd.rho_ps,2) ~= 2 || size(gd.disp_factor,2) ~= 2
    return;
end
g = struct('s_sd', gd.s_sd, 'rho_ps', gd.rho_ps, ...
    'disp_factor', gd.disp_factor);
end

function g = local_static_gamma_ls_disp(rel)
%Build the dispersion summary for a STATIC subject-level gamma fit under the
%location-scale parameterization (analyses 6 and 25, gammascale = 2). Returns []
%for anything else, so the caller falls through to the log-nu chain.
%
%Keyed on the explicit is_ls stamp the LS extractors set on REL.out.gamma_disp,
%NOT on slot shapes. These designs populate pop_sdlog / ind_sdlog / gro_sds
%exactly as their log-nu twins do - that is the whole point, since it lets
%psyrat_ssrel be reused unchanged - so there is no structural signature to key on.
%The stamp is the signature.
%
%Deliberately does NOT accept the log-nu field names. If a future edit makes the
%LS extractor emit s_v/rho_pv "for layout compatibility", this returns [] and the
%run falls through to the log-nu chain, which would then print a person log-nu SD
%and an F = exp(0.5*s_v^2 - 2*cov) correction for a model that has no nu at all.
%Failing closed here is the point.
g = [];
if ~local_has(rel,{'out','gamma_disp'})
    return;
end
gd = rel.out.gamma_disp;
if ~isstruct(gd) || ~isfield(gd,'is_ls') || ~isequal(gd.is_ls,true)
    return;
end
if ~(isfield(gd,'s_sd') && isfield(gd,'rho_ps') && isfield(gd,'disp_factor'))
    return;
end
%SINGLE-COLUMN ONLY. Added with the difference designs (analyses 7/8), whose
%gamma_disp carries one column PER EVENT and which are served by
%local_static_gamma_diff_ls_disp above. Without this check those designs would be
%absorbed here and reported wrongly: median(s_sd(:)) would pool two different
%events' scale SDs into one number, and the caller's subject-level text would be
%printed for the group-level analysis 7. Fail closed rather than summarize a
%layout this branch was not written for.
if size(gd.s_sd,2) ~= 1
    return;
end
g = struct('s_sd', gd.s_sd, 'rho_ps', gd.rho_ps, ...
    'disp_factor', gd.disp_factor);
end

function txt = local_measurement(psyrat_data)
%The score column of the run. The loader writes '(not recorded)' for a result
%without one.
txt = 'not recorded';
if isstruct(psyrat_data) && isfield(psyrat_data,'proc') && isstruct(psyrat_data.proc) && ...
        isscalar(psyrat_data.proc) && isfield(psyrat_data.proc,'measheader')
    m = psyrat_data.proc.measheader;
    if iscell(m) && isscalar(m); m = m{1}; end
    if (ischar(m) || (isstring(m) && isscalar(m) && ~ismissing(m))) && ...
            ~any(strcmp(strtrim(char(m)),{'','(not recorded)'}))
        txt = char(m);
    end
end
end

function lines = local_residual_covariance(rel)
%Whether a Gaussian difference score (analyses 7, 8 and 10) was fitted with the
%residual covariance between its events. The two settings are different models
%under one analysis name (G183). 1 no, 2 yes. The coefficient of analysis 7 goes
%by diffwpcov, the others by diffrescor. An old result of analysis 8 has neither;
%there the draws of the covariance decide.
lines = cell(0,1);
if ~isfield(rel,'analysis') || ...
        ~any(strcmpi(char(string(rel.analysis)),{'ic_diff','trt_diff','ic_diff_sserrvar'})) || ...
        (isfield(rel,'family') && strcmpi(char(string(rel.family)),'gamma')) || ...
        psyrat_gaussian9_origin(rel)
    return
end
txt = 'not recorded';
setting = [];
if strcmpi(rel.analysis,'ic_diff') && isfield(rel,'diffwpcov')
    setting = rel.diffwpcov;
elseif isfield(rel,'diffrescor')
    setting = rel.diffrescor;
elseif strcmpi(rel.analysis,'ic_diff_sserrvar') && isfield(rel,'out') && ...
        isfield(rel.out,'err_varcov') && ~isempty(rel.out.err_varcov)
    draws = rel.out.err_varcov;
    while iscell(draws); draws = draws{1}; end
    if size(draws,2) == 2 && size(draws,3) == 2
        setting = 1 + any(draws(:,2,1) ~= 0);
    end
end
if isequal(setting,1)
    txt = 'not estimated';
elseif isequal(setting,2)
    txt = 'estimated';
end
lines{1,1} = ['Residual covariance between events: ' txt];
end
