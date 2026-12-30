function F = psyrat_gamma_difftrt_fewocc(varargin)
%Few-occasion assessment for a Gamma dynamic two-facet difference result
%(analyses 15/16): the one source of the count and stratum logic behind every
%few-occasion notice those two analyses print.
%
%F = psyrat_gamma_difftrt_fewocc(rel)
%F = psyrat_gamma_difftrt_fewocc(counts, labels)
%
%WHAT IS COUNTED. The FITTED occasion count: the number of distinct occasion
%levels in the data of each fitted stratum. A stored result keeps it in
%REL.out.nocc (one entry per stratum, written at fit time); at fit time the
%estimation passes the same count directly, before a result exists. It is NOT
%the D-study occasion count n'_o that a summary projects to (the viewer's
%"Occasions n'" setting, the 'nocc' option of psyrat_dynrel_summary and
%psyrat_report, and the "n' (occasions)" and "occasion n'" header text). The two
%can differ in either direction: a fit to two occasion levels can be projected
%to one occasion or to six. Only the fitted count says how much the data
%determine the occasion variance, so only it drives these notices.
%
%THE THRESHOLD. A stratum is named when it has fewer than five fitted occasion
%levels (owner ruling R3, 2026-11-16; kept by the adopted instruction of
%2026-11-18). Five is a precautionary disclosure threshold, not an empirical
%boundary of identification: no analysis has shown that five levels suffice or
%that four do not.
%
%WHAT THE NOTICES SAY, AND WHY SO NARROWLY. With few levels the occasion SDs, the
%cross-event occasion correlation and the occasion main-effect variance
%components can be weakly determined by the data, and the occasion SDs and the
%coefficients and SEMs that depend on occasion variance can depend strongly on
%the occasion-SD prior. The notices do NOT say that the cross-event occasion
%correlation depends strongly on that prior. The reason is that this particular
%sensitivity was not established by the analysis the notice rests on. It is NOT
%that the correlation has its own LKJ prior: that separate prior does not imply
%that the correlation's posterior is insensitive to the occasion-SD prior; joint
%posterior dependence can transmit such sensitivity.
%
%Input (either form)
% rel    - a result's REL structure. The count is rel.out.nocc and the stratum
%          labels are rel.out.glabels (used only when it is a cell array).
% counts - the fitted occasion count of each stratum (the fit-time form).
% labels - the stratum labels, one per stratum (used only when it is a cell
%          array); {'none'} for an ungrouped fit.
%
%This function does not decide whether a result IS a Gamma 15/16 result. Every
%caller has its own gate for that and calls this only inside it:
%psyrat_provenance_lines (family, label, gammascale and a coherent target
%stamp), psyrat_startview_dynrel (family, label and gammascale) and
%psyrat_gamma_difftrt_fewocc_console (called only from cases 15 and 16 of
%psyrat_computevarcomp under the Gamma family).
%
%VALIDATION (all or nothing, exactly as the header notice has always applied
%it). The assessment is UNAVAILABLE, and nothing is attributed to any stratum,
%when the count is missing, empty, not numeric, not real, not a vector, has any
%entry that is not a finite positive integer, or has a number of entries that
%differs from the number of labels when there is more than one label. A count of
%[2 NaN] is unavailable as a whole: its one readable entry is not reported,
%because a partly unreadable record cannot be trusted to belong to the strata it
%seems to describe. An unavailable assessment is never read as "five or more".
%
%NAMING. A single-stratum result names no stratum. With several strata, each
%stratum below five is named by its label, or by its index when the label is
%missing, empty or blank, or cannot be converted to one line of text.
%
%Output: a scalar struct F with fields
% state     - 'below' (at least one stratum below five), 'none_below' (every
%             stratum has five or more) or 'unavailable' (see VALIDATION).
% available - true unless state is 'unavailable'.
% counts    - the validated fitted counts as a 1-by-nstrata double row ([] when
%             unavailable).
% low       - indices of the strata below five (1-by-k; [] otherwise).
% names     - 1-by-k cellstr of the display names of those strata ('' for a
%             single-stratum result, which no surface names).
% header    - the full notice for export and report headers. Byte-identical to
%             the line psyrat_provenance_lines printed before this function
%             existed (commit ca1eb77) for every input for which it printed one.
%             '' unless state is 'below'.
% header_unavailable - the header disclosure of an unavailable assessment; ''
%             unless state is 'unavailable'. See HEADER DISCLOSURE below.
% viewer    - the concise on-screen line: the count-based notice when state is
%             'below', the unavailable disclosure when 'unavailable', '' when
%             'none_below'.
% unavailable - the viewer's unavailable disclosure alone ('' otherwise).
% console   - the fit-time console text (no leading or trailing newline); ''
%             unless state is 'below'.
%
%HEADER DISCLOSURE OF AN UNAVAILABLE COUNT (decision of 2026-11-19). Before this
%function, a header printed nothing both when every stratum had five or more
%levels and when the count could not be read. A reader of an exported table
%could not tell those apart and would take the silence as "enough occasions",
%which is the inference the adopted instruction forbids for a result whose count
%is unavailable. So a 15/16 header now carries header_unavailable in that case.
%It is added only where the old header printed nothing because the count was
%unreadable; it never changes a header in which the full notice prints, and it
%never contains the words "Few occasions", which the full notice begins with. In
%practice every Gamma 15/16 fit stores the count (cases 15 and 16 write
%REL.out.nocc for every stratum), so the line appears only for a damaged or
%hand-edited result file.
%
%Never raises: an input that cannot be read gives state 'unavailable'.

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

F = local_unavailable();
try
    if nargin == 1
        %Stored-result form. The reads are the ones the header notice has
        %always made; an error here (rel without an out struct) is caught
        %below and leaves the assessment unavailable.
        rel = varargin{1};
        if ~isfield(rel.out,'nocc'), return; end
        n = rel.out.nocc;
        labels = {};
        if isfield(rel.out,'glabels') && iscell(rel.out.glabels), labels = rel.out.glabels; end
    elseif nargin == 2
        %Fit-time form: the same count and labels, passed directly.
        n = varargin{1};
        labels = {};
        if iscell(varargin{2}), labels = varargin{2}; end
    else
        return;
    end
    F = local_assess(n,labels);
catch
    F = local_unavailable();
end
end

function F = local_assess(n,labels)
%Validate the count, find the strata below five, and build every text.
F = local_unavailable();
%All-or-nothing validation, in the order the header notice has always used.
if ~isnumeric(n) || ~isreal(n) || isempty(n) || ~isvector(n) || ...
        ~all(isfinite(n)) || any(n < 1) || any(n ~= round(n))
    return;
end
%A count that does not match the stored strata cannot be attributed to them.
if numel(labels) > 1 && numel(n) ~= numel(labels), return; end

F = local_blank();
F.state = 'none_below';
F.available = true;
F.counts = double(n(:)');
low = find(n(:)' < 5);
if isempty(low), return; end

F.state = 'below';
F.low = low;
multi = numel(n) > 1;
parts = cell(1,numel(low));     %header and console wording, one per stratum
names = cell(1,numel(low));     %display names ('' for a single stratum)
for k = 1:numel(low)
    g = low(k);
    %n(g), not F.counts(g): the header has always printed the stored value
    %with %d in its own class, so the exact characters are kept.
    parts{k} = sprintf('%d occasion level(s)',n(g));
    names{k} = '';
    if multi
        name = '';
        if numel(labels) >= g
            try
                name = char(string(labels{g}));
            catch
                name = '';   %a label that cannot be text falls back to the index
            end
        end
        if ~ischar(name) || ~isrow(name) || isempty(strtrim(name))
            name = sprintf('%d',g);
        end
        names{k} = name;
        parts{k} = sprintf('%s in stratum %s',parts{k},name);
    end
end
F.names = names;

%The full header notice. Its text is the committed text of ruling R3 and must
%not be reworded (adopted instruction of 2026-11-18, decision 1).
F.header = sprintf(['Few occasions (Gamma analyses 15/16 only): this result has %s. ' ...
    'With fewer than five, the occasion SDs, the cross-event occasion correlation, and ' ...
    'the occasion main-effect variance components can be weakly determined by the data. ' ...
    'The occasion SDs, and the coefficients and SEMs that depend on occasion variance ' ...
    '(most of all the absolute-error stability coefficient), can then depend strongly ' ...
    'on the prior for the occasion SDs. See the analyses 15/16 section of ' ...
    'documentation/priors_and_sensitivity.md.'],strjoin(parts,'; '));

%The concise viewer line. It names the strata, says that the count is the
%FITTED one, and points away from the viewer's "Occasions n'" setting, which
%sets the D-study projection and does not change this count. (Its "Observed
%occasions" choice sets the projection EQUAL to the fitted count, so the line
%must not say the two are always different.)
if multi
    items = cell(1,numel(low));
    for k = 1:numel(low)
        items{k} = sprintf('stratum %s (%d)',names{k},n(low(k)));
    end
    lead = sprintf('Few occasions: fewer than five fitted occasion levels in %s.', ...
        local_join(items));
else
    lead = sprintf('Few occasions: %d fitted occasion level(s), fewer than five.',n(low));
end
F.viewer = [lead ' Occasion SDs, and coefficients and SEMs that depend on occasion ' ...
    'variance, can depend strongly on the occasion-SD prior. Occasions n'' below sets ' ...
    'the D-study projection; it does not change this fitted count. See the export ' ...
    'header and documentation/priors_and_sensitivity.md.'];

%The fit-time console text, worded like the Gaussian test-retest console note.
F.console = sprintf(['Note: this Gamma analysis 15/16 fit has %s. With fewer than ' ...
    'five, the occasion SDs, and the coefficients and SEMs that depend on occasion ' ...
    'variance, can depend strongly on the prior for the occasion SDs ' ...
    '(priors.gamma.dynamic_trt_occ_sd_family and dynamic_trt_occ_sd_scale). The ' ...
    'exported table headers carry the full notice. See the analyses 15/16 section ' ...
    'of documentation/priors_and_sensitivity.md.'],strjoin(parts,'; '));
end

function F = local_blank()
%Every field present and empty, so callers can test fields without isfield.
F = struct('state','unavailable','available',false,'counts',[],'low',[], ...
    'names',{{}},'header','','header_unavailable','','viewer','', ...
    'unavailable','','console','');
end

function F = local_unavailable()
%The unavailable state with its two disclosures. Neither says or implies that
%the result had five or more occasion levels, and neither contains the words
%"Few occasions" that begin the full notice.
F = local_blank();
F.header_unavailable = ['Few-occasion check (Gamma analyses 15/16 only): unavailable. ' ...
    'This result does not store a fitted occasion count that can be read and matched to ' ...
    'its strata, so it cannot show whether a fitted stratum had fewer than five occasion levels, and it is ' ...
    'not taken to have had five or more. With fewer than five, the occasion SDs, and the ' ...
    'coefficients and SEMs that depend on occasion variance, can depend strongly on the ' ...
    'prior for the occasion SDs. See the analyses 15/16 section of ' ...
    'documentation/priors_and_sensitivity.md.'];
F.unavailable = ['Few-occasion check unavailable: this result does not store a fitted ' ...
    'occasion count that can be read and matched to its strata, so it cannot show whether a stratum had fewer than five ' ...
    'occasion levels. With fewer than five, occasion SDs, and coefficients and SEMs that ' ...
    'depend on occasion variance, can depend strongly on the occasion-SD prior. See ' ...
    'documentation/priors_and_sensitivity.md.'];
F.viewer = F.unavailable;
end

function s = local_join(items)
%"a", "a and b", "a, b, and c".
if numel(items) == 1
    s = items{1};
elseif numel(items) == 2
    s = [items{1} ' and ' items{2}];
else
    s = [strjoin(items(1:end-1),', ') ', and ' items{end}];
end
end
