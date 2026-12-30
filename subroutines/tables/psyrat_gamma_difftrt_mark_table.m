function [T,lines] = psyrat_gamma_difftrt_mark_table(T,M,kind,reltype)
%PSYRAT_GAMMA_DIFFTRT_MARK_TABLE Mark the displayed means that the Gamma 15/16 gate did not certify.
%
%  [T,lines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp')
%  [T,lines] = psyrat_gamma_difftrt_mark_table(T,M,'ssrel',reltype)
%
%WHAT THIS IS FOR. Owner ruling 1 of 2026-11-20: a gated quantity whose
%estimated right-tail k is at or above the policy's maximum, or whose k
%cannot be estimated, does not fail the gate; its MEAN is marked "not
%certified". The gate record lists those quantities by name; nothing on
%screen or in an export said which displayed numbers they are. This function
%marks them in the two result tables that can hold them, the variance-
%component table and the analysis-16 participant table, as the viewer and
%psyrat_report build them (psyrat_dynrel_varcomp_concat,
%psyrat_dynrel_ssrel_concat), and returns the line that names them for the
%table's note and the export header. Presentation only.
%
%INPUTS
%  T        the stacked table (column stratum, and symbol for 'varcomp' or
%           id for 'ssrel').
%  M        Q.mean_not_certified of psyrat_gamma_difftrt_gate_lines (stored
%           record, or a fresh one): known, count, source, entries (K-by-5
%           {stratum index, stratum label, gate quantity name, 'khat_high' or
%           'khat_unavailable', k}), passed (true only for a verdict that
%           passed; absent is read as false), note (EARLIER CODE: the
%           sentence that the marks are not applied here).
%  kind     'varcomp' or 'ssrel'.
%  reltype  'ssrel' only: the coefficient kind of the displayed participant
%           table (1 CE, 2 CS, 3 CES).
%
%THE CORRESPONDENCE IS THE SEAM'S NAMING, NOT A SECOND MAPPING. The gate
%names its quantities as psyrat_gamma_difftrt_reported_draws does (its
%header, NAMES): a variance-table row is 'varcomp.' followed by the table's
%own symbol column; a participant row is 'participant.<CE|CS|CES>.<id>.<q>'
%(the gate adds the kind), with <id> the identifier as text (the seam's
%char(string(id))) and <q> one of G, D, ICCg, ICCd, SEMg, SEMd, printed in
%the participant table as gen, dep, iccg, iccd, sem_gen, sem_dep (the seam's
%partq list). Rows are matched by stratum label and that name. Only
%positive-class quantities can be marked (the tail-k rule does not apply to
%bounded or signed ones), so in practice the variance components and SDs and
%the participant SEMs.
%
%WHAT IS MARKED: THE MEAN ONLY. One text column per marked column of means is
%added AT THE END of the table, and only when at least one displayed row is
%marked: 'mean_note' for the variance table (the column estimate), and
%'<stem>_pt_note' for the participant table (the column <stem>_pt). A marked
%row reads "mean not certified (k = 0.964)" or "mean not certified (k not
%estimable)"; every other row reads ''. The interval columns are not touched:
%the gate certifies each endpoint by its own rule.
%
%A RUN THAT DID NOT PASS (coordinator's ruling 1 of unit 10c round 2). The
%marks are kept, but nothing is called certified: a marked row reads "mean
%crossed the tail-k rule (k = 0.964)". The line follows the state
%(M.state; round 4, Major 2): the gate not met, "The fit did not meet the
%sampler and precision gate; in addition, the means of these quantities
%crossed the tail-k rule ..."; the gate met in a run that is not qualified,
%"The sampler and precision gate was met, but the fit is not qualified
%(<reasons>); the means of these quantities crossed the tail-k rule ...".
%"Its interval is certified by its own rule" is written only when M.passed
%is true. A fourth state, 'unknown' (second review of 999267d, finding 8):
%the gate met while the qualification of the selection was not established;
%"The sampler and precision gate was met, but whether the fit is qualified at
%this selection was not established; the means of these quantities crossed
%the tail-k rule ...", with nothing said about the intervals.
%
%A table with no marked row, or M not known for the displayed selection
%(M.known false), is returned EXACTLY as given, so every existing export
%stays byte for byte the same; LINES is then empty, except under EARLIER
%summary code (M.note not empty and stored marks exist), when LINES holds
%M.note: how many means the stored record marked, and that the marks are
%not applied to the table (a READING; words true on every carrier, a report
%file included). A caller decides whether a mark column exists from the
%TABLE (the column mean_note or <stem>_pt_note), never from LINES.
%
%OUTPUT
%  T      the table, with the note column(s) when a row is marked
%  lines  N-by-1 cellstr ({} when nothing is marked): one line naming the
%         marked means of this table and where the marks come from.
%
%Never throws: any error returns T unchanged and no line.
%Base MATLAB only.
%
% See also PSYRAT_GAMMA_DIFFTRT_GATE_LINES, PSYRAT_STARTVIEW_DYNREL, PSYRAT_REPORT.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 4
    reltype = 3;
end
lines = cell(0,1);
T0 = T;
try
    [T,lines] = local_mark(T,M,kind,reltype);
catch
    T = T0;
    lines = cell(0,1);
end
end

% =========================================================================
function [T,lines] = local_mark(T,M,kind,reltype)
lines = cell(0,1);
if isstruct(M) && isscalar(M) && isfield(M,'note') && ischar(M.note) && ~isempty(M.note)
    lines = {M.note};   %EARLIER CODE: the marks are not applied (header)
    return
end
passed = isfield(M,'passed') && isequal(M.passed,true);
%THREE STATES (round 4, Major 2): 'qualified', 'unqualified' (the gate met,
%the run not qualified, for the reasons M.why in words) and 'gate_not_met';
%a record without M.state is read from M.passed.
state = 'gate_not_met';
if passed
    state = 'qualified';
elseif isfield(M,'state') && strcmp(M.state,'unqualified')
    state = 'unqualified';
elseif isfield(M,'state') && strcmp(M.state,'unknown')
    %second review of 999267d, finding 8 (header, the fourth state)
    state = 'unknown';
end
why = '';
if isfield(M,'why') && ischar(M.why)
    why = M.why;
end
if ~(istable(T) && height(T) > 0 && isstruct(M) && isscalar(M) && ...
        isfield(M,'known') && isequal(M.known,true) && isfield(M,'entries') && ...
        iscell(M.entries) && ~isempty(M.entries))
    return
end
E = M.entries;
names = T.Properties.VariableNames;
if ~ismember('stratum',names)
    return
end
strata = cellstr(string(T.stratum));
named = {};          %the text of the line: 'stratum G1: s_io,1 (k = 0.964)'
switch kind
    case 'varcomp'
        if ~ismember('symbol',names)
            return
        end
        sym = cellstr(string(T.symbol));
        note = repmat({''},height(T),1);
        for k = 1:size(E,1)
            hit = strcmp(strata,E{k,2}) & strcmp(strcat('varcomp.',sym),E{k,3});
            if any(hit)
                note(hit) = {local_note(E{k,4},E{k,5},passed)};
                named{end+1} = sprintf('stratum %s: %s (%s)',E{k,2}, ...
                    E{k,3}(numel('varcomp.') + 1:end),local_k(E{k,4},E{k,5})); %#ok<AGROW>
            end
        end
        if ~isempty(named)
            T.mean_note = note;
        end
    case 'ssrel'
        if ~ismember('id',names)
            return
        end
        tags = {'CE','CS','CES'};
        if ~(isnumeric(reltype) && isscalar(reltype) && any(reltype == 1:3))
            return
        end
        prefix = ['participant.' tags{reltype} '.'];
        ids = arrayfun(@(i) local_id(T.id(i)),(1:height(T))','UniformOutput',false);
        qmap = {'G','gen','generalizability coefficient'; ...
            'D','dep','dependability coefficient'; ...
            'ICCg','iccg','ICC (relative error)'; 'ICCd','iccd','ICC (absolute error)'; ...
            'SEMg','sem_gen','relative-error SEM'; 'SEMd','sem_dep','absolute-error SEM'};
        notes = struct();
        for k = 1:size(E,1)
            nm = E{k,3};
            if ~strncmp(nm,prefix,numel(prefix))
                continue
            end
            rest = nm(numel(prefix) + 1:end);
            dot = find(rest == '.',1,'last');
            if isempty(dot)
                continue
            end
            idstr = rest(1:dot - 1);
            q = rest(dot + 1:end);
            m = find(strcmp(qmap(:,1),q),1);
            if isempty(m)
                continue
            end
            col = [qmap{m,2} '_pt_note'];
            hit = strcmp(strata,E{k,2}) & strcmp(ids,idstr);
            if ~any(hit) || ~ismember([qmap{m,2} '_pt'],names)
                continue
            end
            if ~isfield(notes,col)
                notes.(col) = repmat({''},height(T),1);
            end
            notes.(col)(hit) = {local_note(E{k,4},E{k,5},passed)};
            named{end+1} = sprintf('stratum %s: participant %s, %s (%s)',E{k,2},idstr, ...
                qmap{m,3},local_k(E{k,4},E{k,5})); %#ok<AGROW>
        end
        cols = fieldnames(notes);
        for c = 1:numel(cols)
            T.(cols{c}) = notes.(cols{c});
        end
    otherwise
        return
end
if isempty(named)
    return
end
src = '';
if isfield(M,'source') && ischar(M.source) && ~isempty(M.source)
    src = [', ' M.source];
end
switch state
    case 'qualified'
        lines{end+1,1} = sprintf(['Mean not certified (sampler and precision gate, tail k%s): ' ...
            '%s. Only the posterior mean of each is marked; its interval is certified by its ' ...
            'own rule.'],src,strjoin(named,'; '));
    case 'unqualified'
        lines{end+1,1} = sprintf(['The sampler and precision gate was met, but the fit is not ' ...
            'qualified (%s); the means of these quantities crossed the tail-k rule (tail k%s): ' ...
            '%s.'],local_or(why,'reason not recorded'),src,strjoin(named,'; '));
    case 'unknown'
        lines{end+1,1} = sprintf(['The sampler and precision gate was met, but whether the fit ' ...
            'is qualified at this selection was not established; the means of these quantities ' ...
            'crossed the tail-k rule (tail k%s): %s.'],src,strjoin(named,'; '));
    otherwise
        lines{end+1,1} = sprintf(['The fit did not meet the sampler and precision gate; in ' ...
            'addition, the means of these quantities crossed the tail-k rule (tail k%s): %s.'], ...
            src,strjoin(named,'; '));
end
end

function s = local_or(s,default)
if isempty(s)
    s = default;
end
end

function t = local_note(kind,k,passed)
if passed
    t = ['mean not certified (' local_k(kind,k) ')'];
else
    t = ['mean crossed the tail-k rule (' local_k(kind,k) ')'];
end
end

function t = local_k(kind,k)
if strcmp(kind,'khat_unavailable')
    t = 'k not estimable';
elseif isnumeric(k) && isscalar(k) && isfinite(k)
    t = sprintf('k = %.3g',k);
else
    t = 'k not recorded';
end
end

function s = local_id(id)
%The identifier as text, the seam's rule (local_id_string: char(string(id))).
if iscell(id)
    id = id{1};
end
s = char(string(id));
end
