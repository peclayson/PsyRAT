function [tf,analysis,resolved] = psyrat_gamma_difftrt_selected(psyrat_prefs,psyrat_data)
%PSYRAT_GAMMA_DIFFTRT_SELECTED True when a run will be fitted as Gamma analysis 15 or 16.
%   [TF,ANALYSIS,RESOLVED] = PSYRAT_GAMMA_DIFFTRT_SELECTED(PSYRAT_PREFS,PSYRAT_DATA)
%   answers, BEFORE any fit, whether psyrat_computevarcompwarp's call of
%   psyrat_computevarcomp will resolve to one of the two Gamma two-occasion
%   dynamic difference-score analyses:
%     15  ic_diff_dynrel_trt           group-level residual (sserrvar = 1)
%     16  ic_diff_dynrel_sserrvar_trt  per-participant residual (sserrvar = 2)
%   TF is a logical scalar, ANALYSIS is 15, 16, or NaN when TF is false, and
%   RESOLVED records the settings exactly as the engine will see them, so a
%   caller can store what the decision rested on.
%
%   WHY A PREDICATE EXISTS. The analysis number is resolved only inside
%   psyrat_computevarcomp, after the fit has been set up. The shipped sampler
%   setting of the release specification (R4_SPEC_CONSOLIDATED.md, section
%   3.3, "Shipped setting, analyses 15 and 16 only") must be applied to the
%   iteration counts BEFORE that call, by psyrat_gamma_difftrt_prefit, so the
%   wrapper needs to know in advance which analysis the engine will pick.
%   This function MIRRORS THE RESOLVER, in the house style of the precedent
%   in subroutines/guis/psyrat_startproc.m (search "MIRRORS the resolver"),
%   which derives the restricted-design number of the Gamma analyses
%   14/25/27 from the same settings for the same reason.
%
%   WHAT IS MIRRORED, LINE BY LINE (line numbers of the two files as read on
%   2026-11-19 at branch gamma1516/u06-refit; they move with every edit, so
%   search for the quoted text rather than trusting a number):
%
%   psyrat_computevarcompwarp.m (WARP), the arguments it passes:
%     family      lines 213-218: proc.family when present and not empty,
%                 lower(char(.)); otherwise 'gaussian'.
%     dynrel      lines 369-374: proc.dynrel when present and not empty,
%                 otherwise 1.
%     splits      lines 378-383: proc.splits when present and not empty,
%                 otherwise 1.
%     diffest     line 471: proc.diffest, passed as it is.
%     sserrvar    line 470: 'sserrvar' receives proc.ssubjrel ('ssubjrel'
%                 itself is not passed, so the engine's alias branch at
%                 psyrat_computevarcomp.m lines 273-290 is never used).
%     diffrescor  lines 310-314: proc.diffrescor when the field exists (even
%                 when empty), otherwise 1.
%     diffwpcov   line 474: proc.diffwpcov, passed as it is.
%     gammascale  lines 435-439: forwarded only when proc.gammascale is not
%                 empty.
%     data        line 465: psyrat_data.proc.data, the table, unchanged.
%   The wrapper canonicalizes proc (psyrat_canonicalize_proc and
%   psyrat_sync_samplingprefs, lines 132-133) BEFORE it calls the prefit
%   function, so the PSYRAT_PREFS a caller passes here from the wrapper are
%   the canonical ones. This function still applies the engine's own rules
%   below to the raw values, so it gives the same answer for preferences
%   that were not canonicalized.
%
%   psyrat_computevarcomp.m (CVC), how the engine treats those arguments:
%     sserrvar    lines 250-272: an empty value means 1; a value other than
%                 1 or 2 is an error.
%     family      lines 327-338: lower(char(string(.))); only 'gaussian' and
%                 'gamma' are accepted.
%     dynrel      lines 343-356: 1 or 2, anything else is an error.
%     splits      lines 365-378: 1, 2 or 3, anything else is an error.
%     diffest     lines 381-386: taken as passed.
%     diffrescor  lines 389-415: an empty value means 1 and "not provided";
%                 a provided value other than 1 or 2 is an error.
%     diffwpcov   lines 448-472: the same convention as diffrescor.
%     concurrent  lines 474-480: diffwpcov = 2 makes diffrescor 2; a
%                 provided diffwpcov of 1 makes diffrescor 1; otherwise
%                 diffrescor keeps its value.
%     time        lines 969-974: ntime = length(unique(datatable.time(:)))
%                 when the table has a column whose name equals 'time' up to
%                 case (strcmpi), else 0. The column is then READ as
%                 datatable.time, so a column named 'Time' would make the
%                 engine fail; it is treated here as no resolution.
%     resolver    lines 1094-1102 (splits > 1 with dynrel = 2 is an error),
%                 1113-1135 (splits = 3 routes to 23/24 first), 1135-1185:
%                 with dynrel = 2, diffest = 2 (diffest = 3 goes to 28/29
%                 first) and ntime > 0,
%                   sserrvar 1 and diffrescor ~= 2  -> analysis 15
%                   sserrvar 2 and diffrescor ~= 2  -> analysis 16
%                 (diffrescor = 2 gives 18, 20 or 22 instead).
%     gammascale  lines 1538-1542 of the file at the time of reading
%                 (search "Omit ''gammascale'' or use 2"): a Gamma 15/16
%                 run with an explicit gammascale other than 2 is refused
%                 before any fit. An empty value resolves to 2 for
%                 these analyses (the context-aware default block, search
%                 "CONTEXT-AWARE DEFAULT").
%   Only analyses 15 and 16 under the Gamma family count. The Gaussian arms
%   of 15 and 16 exist and are routed by the same lines; they are not
%   selected here, because the shipped setting and the gate of the
%   specification apply to the Gamma family alone (section 3.2, "Scope").
%
%   WHAT IS NOT MIRRORED. Validation errors the engine raises for other
%   reasons before any fit (a malformed 'dispersion', invalid priors, a
%   preflight failure on the data, a missing dimension column) are not
%   reproduced. For such a run this function can answer true although the
%   engine stops with an error. The only consequence is that
%   psyrat_gamma_difftrt_prefit has printed its notice and changed the
%   iteration counts in memory before the error; nothing is fitted or saved.
%   The reverse direction cannot happen silently: psyrat_gamma_difftrt_postfit
%   checks the fitted result against this answer in both directions and
%   raises before anything is saved (see its header).
%
%   PURE. The function reads its two inputs and nothing else (no file, no
%   preference on disk, no environment variable, no random number), keeps no
%   state, changes nothing, and never throws: anything it cannot read is a
%   false answer with the reason in RESOLVED.why.
%
%   Inputs
%     PSYRAT_PREFS  toolbox preferences; reads psyrat_prefs.proc.
%     PSYRAT_DATA   toolbox data; reads psyrat_data.proc.data (the
%                   long-format table). A table may also be passed directly.
%
%   Outputs
%     TF        logical scalar
%     ANALYSIS  15 or 16 when TF is true, NaN otherwise
%     RESOLVED  struct: family, dynrel, splits, diffest, sserrvar,
%               diffrescor (the engine's effective value), gammascale
%               ([] when not forwarded), has_time, nrows, and why ('' when
%               TF is true, else the first condition that failed)
%
%   See also PSYRAT_GAMMA_DIFFTRT_PREFIT, PSYRAT_GAMMA_DIFFTRT_POSTFIT.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

tf = false;
analysis = NaN;
resolved = struct('family','','dynrel',[],'splits',[],'diffest',[], ...
    'sserrvar',[],'diffrescor',[],'gammascale',[],'has_time',false, ...
    'nrows',0,'why','');

try
    %--- the preferences --------------------------------------------------
    if nargin < 1 || ~isstruct(psyrat_prefs) || ~isscalar(psyrat_prefs) || ...
            ~isfield(psyrat_prefs,'proc') || ~isstruct(psyrat_prefs.proc) || ...
            ~isscalar(psyrat_prefs.proc)
        resolved.why = 'no_proc_preferences';
        return
    end
    p = psyrat_prefs.proc;

    %family: WARP lines 213-218, then CVC lines 327-338
    family = 'gaussian';
    if isfield(p,'family') && ~isempty(p.family)
        family = lower(char(p.family));
    end
    resolved.family = family;
    if ~strcmp(family,'gamma')
        resolved.why = 'family_not_gamma';
        return
    end

    %dynrel: WARP lines 369-374; the engine accepts 1 or 2 (CVC 351)
    dynrel = 1;
    if isfield(p,'dynrel') && ~isempty(p.dynrel)
        dynrel = p.dynrel;
    end
    resolved.dynrel = dynrel;
    if ~local_is_value(dynrel,2)
        resolved.why = 'dynrel_not_2';
        return
    end

    %splits: WARP lines 378-383. With dynrel = 2 only splits = 1 reaches the
    %dynamic branch: splits > 1 is an error (CVC 1094-1102).
    splits = 1;
    if isfield(p,'splits') && ~isempty(p.splits)
        splits = p.splits;
    end
    resolved.splits = splits;
    if ~local_is_value(splits,1)
        resolved.why = 'splits_not_1';
        return
    end

    %diffest: passed unchanged (WARP 471). diffest = 3 routes to 28/29 and
    %diffest = 1 to 14/27 (CVC 1136-1199), so only 2 can give 15/16.
    if ~isfield(p,'diffest')
        resolved.why = 'diffest_missing';
        return
    end
    diffest = p.diffest;
    resolved.diffest = diffest;
    if ~local_is_value(diffest,2)
        resolved.why = 'diffest_not_2';
        return
    end

    %sserrvar: WARP passes proc.ssubjrel as 'sserrvar' (WARP 470); empty
    %means 1, and only 1 or 2 is accepted (CVC 250-272). Preferences that
    %were not canonicalized may hold only the legacy name sserrvar; the
    %canonicalizer copies it into ssubjrel before the engine call, so it is
    %read here in that case.
    sserrvar = 1;
    if isfield(p,'ssubjrel') && ~isempty(p.ssubjrel)
        sserrvar = p.ssubjrel;
    elseif isfield(p,'sserrvar') && ~isempty(p.sserrvar)
        sserrvar = p.sserrvar;
    end
    resolved.sserrvar = sserrvar;
    if ~(local_is_value(sserrvar,1) || local_is_value(sserrvar,2))
        resolved.why = 'sserrvar_not_1_or_2';
        return
    end

    %effective diffrescor: WARP lines 310-314 and 474, then CVC 389-480
    rescor_arg = 1;
    if isfield(p,'diffrescor')
        rescor_arg = p.diffrescor;
    end
    %A missing diffwpcov is backfilled from diffrescor by the canonicalizer
    %before the engine call, which gives the same effective value as
    %treating it as not provided here.
    wpcov_arg = [];
    if isfield(p,'diffwpcov')
        wpcov_arg = p.diffwpcov;
    end
    rescor_provided = ~isempty(rescor_arg);
    if ~rescor_provided
        rescor_arg = 1;
    end
    if rescor_provided && ~(local_is_value(rescor_arg,1) || local_is_value(rescor_arg,2))
        resolved.why = 'diffrescor_invalid';
        return
    end
    wpcov_provided = ~isempty(wpcov_arg);
    if ~wpcov_provided
        wpcov_arg = 1;
    end
    if wpcov_provided && ~(local_is_value(wpcov_arg,1) || local_is_value(wpcov_arg,2))
        resolved.why = 'diffwpcov_invalid';
        return
    end
    diffrescor = rescor_arg;
    if local_is_value(wpcov_arg,2)
        diffrescor = 2;
    elseif wpcov_provided
        diffrescor = 1;
    end
    resolved.diffrescor = diffrescor;
    if local_is_value(diffrescor,2)
        resolved.why = 'concurrent_residual_correlation';
        return
    end

    %gammascale: forwarded only when not empty (WARP 435-439). An explicit
    %value other than 2 is refused for 15/16 before any fit (CVC, search
    %"Omit ''gammascale'' or use 2").
    gammascale = [];
    if isfield(p,'gammascale') && ~isempty(p.gammascale)
        gammascale = p.gammascale;
    end
    resolved.gammascale = gammascale;
    if ~isempty(gammascale) && ~local_is_value(gammascale,2)
        resolved.why = 'gammascale_not_2';
        return
    end

    %--- the data: an occasion facet (CVC 969-974) ------------------------
    T = [];
    if istable(psyrat_data)
        T = psyrat_data;
    elseif isstruct(psyrat_data) && isscalar(psyrat_data) && ...
            isfield(psyrat_data,'proc') && isstruct(psyrat_data.proc) && ...
            isscalar(psyrat_data.proc) && isfield(psyrat_data.proc,'data') && ...
            istable(psyrat_data.proc.data)
        T = psyrat_data.proc.data;
    end
    if ~istable(T)
        resolved.why = 'no_data_table';
        return
    end
    names = T.Properties.VariableNames;
    resolved.nrows = height(T);
    %The engine tests the name with strcmpi and then reads datatable.time,
    %so only a column named exactly 'time' gives an occasion count.
    resolved.has_time = any(strcmp(names,'time'));
    if ~resolved.has_time
        resolved.why = 'no_time_column';
        return
    end
    %ntime = length(unique(datatable.time(:))) is positive exactly when the
    %table has at least one row: unique of a nonempty column is nonempty.
    if height(T) < 1
        resolved.why = 'no_rows';
        return
    end

    %--- the resolver (CVC 1176-1185) -------------------------------------
    if local_is_value(sserrvar,1)
        analysis = 15;
    else
        analysis = 16;
    end
    tf = true;
catch err
    %Never throw: an unreadable input is a false answer with its reason.
    tf = false;
    analysis = NaN;
    resolved.why = ['error:' err.identifier];
end
end

function ok = local_is_value(v,target)
%True when V is a real numeric or logical scalar equal to TARGET. The
%engine compares with ==, which would also accept a logical true for 1;
%isequal on a double copy keeps that behavior and rejects empty, text,
%vectors and NaN.
ok = (isnumeric(v) || islogical(v)) && isscalar(v) && isreal(v) && ...
    isequal(double(v),target);
end
