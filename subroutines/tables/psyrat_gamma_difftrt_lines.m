function lines = psyrat_gamma_difftrt_lines(summ,isperpart,specific)
%Captions for the explicit Gamma LS dynamic two-facet difference target.
%A valid version-1 or version-2 target identifies this design. The standard
%caption describes the estimand and fitted-design limits without a maturity label.
%
%  lines = psyrat_gamma_difftrt_lines(summ,isperpart)
%  lines = psyrat_gamma_difftrt_lines(summ,isperpart,specific)
%  n = psyrat_gamma_difftrt_lines('marked_count',summ,own)
%  t = psyrat_gamma_difftrt_lines('general_clause')
%  c = psyrat_gamma_difftrt_lines('region_notice',A)
%
%'region_notice' (pre-freeze review, C8) returns the tested-region notice
%of the label entry A (L.analysis15 or L.analysis16 of a resolved label) as
%a 1-by-n cell of sentences, n 0 or 1, in the words of this function's own
%lines: the "could not be checked" notice, or the outside-region notice, and
%nothing for an entry that shows no validated label or lies inside the
%region. The viewer's main note and the 'evaluated' qualification line
%(psyrat_gamma_difftrt_gate_lines) take it from here, so that one label is
%printed with the same notice on every carrier. It throws on a malformed
%notice, so that the caller omits the unverified label.
%
%MEANS NOT CERTIFIED (owner ruling 1 of 2026-11-20; coordinator's ruling 2
%of unit 10c round 2). A result can carry a validated label while some of
%its reported quantities have a mean marked not certified (tail k). Two
%statements say so:
%  - the GENERAL CLAUSE, unconditional and without a count, is appended to
%    the label line of every validated label, on every carrier (this
%    function's first line; the figure caption and the viewer's main label
%    note take it from the 'general_clause' service). The clause is omitted
%    when the table assigns no label.
%  - the SPECIFIC SENTENCE, with the count at the displayed selection, is
%    written only on carriers that show tables, only when that count is
%    known and above zero, and once per header: SPECIFIC true asks for it
%    (the viewer's participant-table note); omitted, it is written when the
%    carrier is REL.out (it holds conv: the provenance header, which every
%    export header and report file carries), and not on a summary (the
%    estimand note, which shares those headers). No sentence is written when
%    the count is not known.
%The count is that of the label the carrier holds (L.(own).mean_not_
%certified, copied by the resolver from the record of the verdict shown),
%read first, so two carriers handed the SAME label give the same count; at
%the DISPLAYED coefficient kind (L.selection.reltype when it is
%one kind, else 3, the kind the viewer and the summary open at), never the
%sum over the three kinds.
%
%WHICH LABEL A CARRIER HOLDS is not decided here: this function prints the
%label it is given. That the estimand lines and the provenance lines of one
%export agree is the callers' doing (code review of the solfix2 diff, M1):
%the viewer's export, window notes and figure and psyrat_report ask the
%resolver once per carrier ('label_current') and, when a label may not be
%printed any more, hand every line set of that carrier the summary without
%it, so all of them describe the estimand without that label.
%
%'marked_count' returns that count for analysis OWN ('analysis15' or
%'analysis16'), NaN when it is not known here.
if ischar(summ) && strcmp(summ,'general_clause')
    lines = local_general_clause();
    return
end
if ischar(summ) && strcmp(summ,'region_notice')
    %Pre-freeze review, C8 (header, 'region_notice'). May throw on a
    %malformed notice; the caller then omits the unverified label.
    lines = local_region_lines(isperpart,'');
    return
end
if ischar(summ) && strcmp(summ,'marked_count')
    lines = NaN;
    try
        S = isperpart;          %the carrier (a summary, or REL.out)
        own = 'analysis15';
        if nargin >= 3 && ischar(specific)
            own = specific;
        end
        M = local_marked_count(S,S.gamma_difftrt_label,own);
        lines = M.n;
    catch
        lines = NaN;
    end
    return
end
if nargin < 2; isperpart = false; end
if nargin < 3 || isempty(specific)
    %the provenance carrier (REL.out) holds conv; a summary does not
    specific = isstruct(summ) && isscalar(summ) && isfield(summ,'conv');
end
lines = cell(0,1);
if ~isstruct(summ) || ~isscalar(summ) || ~isfield(summ,'gamma_difftrt_target') || isempty(summ.gamma_difftrt_target)
    return;
end
t = summ.gamma_difftrt_target;
%Presentation is best-effort for legacy/malformed carriers. Refuse to invent
%a target label; the numerical summary independently raises the precise error.
if ~isstruct(t) || ~isscalar(t) || ~isfield(t,'analysis'); return; end
try
    candidate = struct('analysis',t.analysis,'family','gamma','gammascale',2,...
        'out',struct('gamma_difftrt_target',t));
    psyrat_gamma_difftrt_target(candidate);
catch
    return;
end
if strcmp(t.surface_target,'population_marginal')
    surface = 'population-marginal observation variance';
else
    surface = 'typical-person observation variance (zero person log-SD effects)';
end
%The label is resolved at view time (psyrat_gamma_difftrt_qualification;
%specification 3.4) and rides on the summary as summ.gamma_difftrt_label.
%A carrier without a current validated label uses the estimand description.
[word,labeltext,extra] = local_label_words(summ,t.analysis,isequal(specific,true));
if isempty(word)
    lines{end+1,1} = ['Gamma dynamic two-facet difference: ' ...
        'component recovery and Monte Carlo precision must be assessed for the fitted design; ' ...
        'few occasion levels can leave observed-scale components poorly estimated.'];
else
    lines{end+1,1} = sprintf('%s Gamma dynamic two-facet difference: %s %s',word,labeltext, ...
        local_general_clause());
end
lines{end+1,1} = ['Surface: population mean components and highest-order remainder plus ' surface '.'];
lines{end+1,1} = ['Covariance: independent observation errors; all model-implied shared-factor ' ...
    'mean covariances, including the highest-order remainder, are retained.'];
lines{end+1,1} = ['Counts: nested shared ordinal trial levels and equal shared occasion sets; ' ...
    'balanced crossed D-study projection, not the exact variance of irregular observed averages.'];
if isperpart
    lines{end+1,1} = ['Participant coefficients: population mean components and remainder at own z, ' ...
        'plus own observation variance; this is not a fully person-conditioned decomposition.'];
    lines{end+1,1} = ['Participant counts: per-event median trials per occupied occasion; ' ...
        'nocc_projection is the selected common D-study occasion count used for coefficients. ' ...
        'Observed occs1/occs2 are descriptive only.'];
end
%Label lines that exist only once the label table names a validated label
%(appended last, so that callers that drop a line by position are not
%disturbed). Empty when the table assigns no label.
for k = 1:numel(extra)
    lines{end+1,1} = extra{k}; %#ok<AGROW>
end
end

function [word,labeltext,extra] = local_label_words(summ,analysis,specific)
%WORD is 'Supported' or 'Experimental' when the resolved label of this
%result's own analysis is a validated label, '' otherwise; LABELTEXT is the label
%table's line. EXTRA holds the lines that exist only after the table is
%filled: why a label of the table is not shown, the notice that the tested
%region could not be checked, the outside-region notice, and, for an
%analysis-16 result, the analysis-15 label when it differs.
%Never throws; an unreadable label leaves the estimand description.
word = '';
labeltext = '';
extra = {};
try
    if ~isfield(summ,'gamma_difftrt_label') || ~isstruct(summ.gamma_difftrt_label)
        return
    end
    L = summ.gamma_difftrt_label;
    own = 'analysis15';
    if strcmp(analysis,'ic_diff_dynrel_sserrvar_trt')
        own = 'analysis16';
    end
    A = L.(own);
    [word,labeltext] = local_word(A);
    withheld = local_withheld_reason(A,word);
    if ~isempty(withheld)
        extra{end+1} = withheld;
    end
    notes = local_region_lines(A,'');
    if ~isempty(notes) && A.region_unchecked
        extra = [extra notes];
    end
    %The SPECIFIC SENTENCE (header): a validated label, a table carrier,
    %and a count known and above zero; no sentence otherwise.
    if ~isempty(word) && specific
        M = local_marked_count(summ,L,own);
        if isfinite(M.n) && M.n > 0
            extra{end+1} = local_specific_sentence(M);
        end
    end
    if ~isempty(notes) && ~A.region_unchecked
        extra = [extra notes];
    end
    if strcmp(own,'analysis16')
        [w15,text15] = local_word(L.analysis15);
        notices15 = local_region_lines(L.analysis15,'');
        withheld15 = local_withheld_reason(L.analysis15,w15);
        if ~strcmp(w15,word) || ~strcmp(text15,labeltext) || ...
                ~isequal(notices15,notes) || ~strcmp(withheld15,withheld)
            %Second review of 999267d, finding 11: a validated analysis-15
            %label printed here is a label line of its own, so it carries the
            %general clause like every validated label on every carrier
            %(ruling 2), also when the result's own analysis-16 label is
            %unassigned and this is the only validated label shown.
            validated15 = ~isempty(w15);
            if isempty(w15)
                w15 = 'no maturity label assigned';
            end
            extra{end+1} = sprintf(['Analysis-15 quantities of this result (group ' ...
                'surface and variance components): %s.'],w15);
            if validated15
                %Pre-freeze review, C3: the analysis-15 entry's own text line
                %and tested-region notice, in the form of the primary label
                %line (label, text, general clause; the notices as lines of
                %their own after it). Without them an Experimental
                %analysis-15 label would be printed without its design,
                %counts and scope.
                if ischar(text15) && ~isempty(text15)
                    extra{end} = [extra{end} ' ' text15];
                end
                extra{end} = [extra{end} ' ' local_general_clause()];
                notes15 = local_region_lines(L.analysis15,'analysis 15');
                extra = [extra notes15];
            elseif ~isempty(withheld15)
                extra{end} = [extra{end} ' ' withheld15];
            end
        end
    end
catch
    word = '';
    labeltext = '';
    extra = {};
end
end

function line = local_withheld_reason(A,word)
%The recorded table label and the reason this result cannot carry it.
line = '';
if ~isempty(word) || ~any(strcmp(A.table_label,{'supported','experimental'}))
    return
end
reasons = reshape(A.reasons,1,[]);
for k = 1:numel(reasons)
    if startsWith(reasons{k},{'label_entry_incomplete:','region_bound_malformed:'})
        reasons{k} = psyrat_gamma_difftrt_gate_lines('code_words',reasons{k});
    end
end
line = sprintf('Not shown as %s: %s.',local_title(A.table_label),strjoin(reasons,', '));
end

function c = local_region_lines(A,whose)
%Pre-freeze review, C3 and C8: the tested-region notices of one VALIDATED
%label entry A, as a 1-by-n cell of sentences (n is 0 or 1): the "could
%not be checked" notice when region_unchecked is true, else the
%outside-region notice when outside_region is true, else nothing. The
%words are those of the primary label line of this file (local_label_
%words); WHOSE, when not empty, names the analysis ('analysis 15'), so that
%the notice of a secondary label is not read as the result's own. An entry
%that is not a validated label, or that cannot be read, gives no notice
%here. Throws on a malformed notice (outside_region true without readable
%entries), so the caller can omit a label whose notice is unreadable.
c = cell(1,0);
word = local_word(A);
if isempty(word)
    return
end
of = '';
if nargin >= 2 && ~isempty(whose)
    of = [' of ' whose];
end
%All resolved validated entries carry both flags. A copy that lost one
%cannot establish that the current display falls within the tested region.
if ~(isfield(A,'region_unchecked') && islogical(A.region_unchecked) && ...
        isscalar(A.region_unchecked) && isfield(A,'outside_region'))
    error('psyrat:gammaDifftrt:regionUnreadable','Missing or unreadable tested-region status.');
end
if A.region_unchecked
    if ~isempty(A.outside_region) || ~ischar(A.region_notice.reason) || isempty(A.region_notice.reason)
        error('psyrat:gammaDifftrt:regionUnreadable','Incomplete reason for an unchecked region.');
    end
    c{end+1} = sprintf(['The tested region of the validation%s could not be ' ...
        'checked for this result (%s).'],of,A.region_notice.reason);
elseif ~(islogical(A.outside_region) && isscalar(A.outside_region))
    error('psyrat:gammaDifftrt:regionUnreadable','Unreadable tested-region verdict.');
elseif ~A.outside_region && isfield(A,'region_notice') && ...
        (isequal(A.region_notice.outside,true) || ~isempty(A.region_notice.entries) || ...
         isequal(A.region_notice.unchecked,true))
    error('psyrat:gammaDifftrt:regionUnreadable','Stored region notice disagrees with the resolved status.');
elseif A.outside_region
    q = unique({A.region_notice.entries.quantity},'stable');
    if isempty(q) || ~iscellstr(q) || any(cellfun(@isempty,q))
        error('psyrat:gammaDifftrt:regionUnreadable','Missing outside-region dimensions.');
    end
    c{end+1} = sprintf('Outside the tested region of the validation%s: %s.', ...
        of,strjoin(strrep(q,'_',' '),', '));
end
end

function t = local_general_clause()
%The general clause (header): unconditional, without a count.
t = ['A result can carry this label while one or more of its reported quantities ' ...
    'have a mean marked not certified (tail k).'];
end

function t = local_specific_sentence(M)
%"At this selection, 3 reported quantities have their mean marked not
%certified (tail k): 1 variance component, 2 participant SEMs (exported
%participant table)."
if M.n == 1
    head = 'At this selection, 1 reported quantity has its mean';
else
    head = sprintf('At this selection, %d reported quantities have their mean',M.n);
end
items = {};
if M.nvar > 0 || M.npart == 0
    items{end+1} = local_n(M.nvar,'variance component','variance components');
end
if M.npart > 0
    items{end+1} = [local_n(M.npart,'participant SEM','participant SEMs') ...
        ' (exported participant table)'];
end
t = sprintf('%s marked not certified (tail k): %s.',head,strjoin(items,', '));
end

function t = local_n(n,one,many)
if n == 1
    t = ['1 ' one];
else
    t = sprintf('%d %s',n,many);
end
end

function M = local_marked_count(summ,L,own)
%The marked table rows of analysis OWN at the displayed selection and
%coefficient kind (header): M.n (NaN when not known here), M.nvar (variance
%components), M.npart (participant rows of the displayed kind).
%  1. The label first: L.(own).mean_not_certified, the resolver's copy of
%     the record of the verdict shown (count, count_at_kind,
%     n_participant_rows; [] where not known). When the label holds the
%     field, nothing else is read, so every carrier of one label gives one
%     count.
%  2. A label without the field (a resolver older than unit 10c): the gate
%     record the resolver evaluated (L.gate_record), else, when the verdict
%     shown is the stored one, the stored qualification of a carrier that
%     holds conv (REL.out). A record that predates the rulings (no
%     mean_not_certified field) marked nothing: 0.
M = struct('n',NaN,'nvar',NaN,'npart',NaN);
try
    is16 = strcmp(own,'analysis16');
    kind = 3;
    if isfield(L,'selection') && isstruct(L.selection) && isfield(L.selection,'reltype')
        r = L.selection.reltype;
        if isnumeric(r) && isscalar(r) && any(r == 1:3)
            kind = double(r);
        end
    end
    A = L.(own);
    if isfield(A,'mean_not_certified')
        M = local_from_record(A.mean_not_certified,is16,kind);
        return
    end
    G = [];
    if isfield(L,'gate_record')
        G = L.gate_record;
    end
    if isstruct(G) && isscalar(G) && isfield(G,own)
        g = G.(own);
        if isfield(g,'mean_not_certified')
            M = local_from_record(g.mean_not_certified,is16,kind);
        else
            M = struct('n',0,'nvar',0,'npart',0);
        end
        return
    end
    if isfield(A,'qualification_source') && strcmp(A.qualification_source,'stored_fit_verdict') && ...
            isfield(summ,'conv') && isstruct(summ.conv) && ...
            isfield(summ.conv,'gamma_difftrt_qualification')
        a = summ.conv.gamma_difftrt_qualification.(own);
        if isfield(a,'mean_not_certified')
            M = local_from_record(a.mean_not_certified,is16,kind);
        else
            M = struct('n',0,'nvar',0,'npart',0);
        end
    end
catch
    M = struct('n',NaN,'nvar',NaN,'npart',NaN);
end
end

function M = local_from_record(m,is16,kind)
%count, count_at_kind and n_participant_rows of one record, at KIND. The
%variance rows are counted once for every kind: count minus the participant
%rows; the participant rows of KIND are count_at_kind(KIND) minus those.
M = struct('n',NaN,'nvar',NaN,'npart',NaN);
if ~(isstruct(m) && isscalar(m) && isfield(m,'count'))
    return
end
c = m.count;
if ~(isnumeric(c) && isscalar(c) && isfinite(c))
    return
end
if ~is16
    M = struct('n',double(c),'nvar',double(c),'npart',0);
    return
end
np = [];
ck = [];
if isfield(m,'n_participant_rows')
    np = m.n_participant_rows;
elseif isfield(m,'quantities') && iscell(m.quantities)
    %the stored qualification keeps the names ('stratum <s>: <name>'), not
    %this number (psyrat_gamma_difftrt_finalize): counted from them
    np = nnz(~cellfun(@isempty,regexp(m.quantities, ...
        '^(stratum [^:]*: )?participant\.','once')));
end
if isfield(m,'count_at_kind'); ck = m.count_at_kind; end
%Only the entry of the displayed kind need be known (unit 10c round 4,
%Major 1): a gate evaluated at one kind gives [NaN NaN n]; the resolver's
%copy holds a 1-by-3 cell with [] for a kind not evaluated.
e = NaN;
if numel(ck) == 3 && iscell(ck)
    e = ck{kind};
elseif numel(ck) == 3 && isnumeric(ck)
    e = ck(kind);
end
if isnumeric(np) && isscalar(np) && isfinite(np) && isnumeric(e) && isscalar(e) && isfinite(e)
    nvar = double(c) - double(np);
    n = double(e);
    M = struct('n',n,'nvar',nvar,'npart',n - nvar);
end
end

function [word,labeltext] = local_word(A)
word = '';
labeltext = '';
if isstruct(A) && isscalar(A) && isfield(A,'status') && strcmp(A.status,'validated_label') && ...
        any(strcmp(A.label,{'supported','experimental'}))
    word = local_title(A.label);
    labeltext = A.text;
end
end

function w = local_title(label)
w = [upper(label(1)) label(2:end)];
end
