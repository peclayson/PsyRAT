function key = psyrat_analysis_key(analysis)
%Map a stored PsyRAT analysis label to its psyrat_relsummary dispatch key.
%
% key = psyrat_analysis_key(analysis)
%
%A PsyRAT result records its design in REL.analysis (for example 'ic',
%'trt_sserrvar' or 'ic_diff'). psyrat_relsummary does not take that label. It
%takes a dispatch key (for example 'sing', 'trt_sserr' or 'sing_diff') that
%selects one of its seven summary branches. Each of the seven labels below has
%exactly one matching key, and this function returns it.
%
%This function is the reference copy of that label-to-key map: five
%hand-written copies in other files are checked against it by
%tests/TestAnalysisKeyMap.m (the error text in psyrat_relsummary and the table
%in manual chapter 14 also state the map and are not checked).
%psyrat_relsummary is its first caller: it uses the map to refuse a key that
%does not match the stored label, because a wrong key can otherwise run the
%wrong branch on the stored components. Five other sites still carry their own
%hand-written copy of the map (psyrat_startview_sing, psyrat_startview_trt,
%psyrat_relfigures, psyrat_criterionfigures and psyrat_workflow_runs).
%tests/TestAnalysisKeyMap.m checks each of those copies against this function,
%so a copy that drifts fails a test instead of drifting silently.
%
%Input
% analysis - the REL.analysis label (char or string scalar). A missing or
%            empty label is read as 'ic', the one-facet default that results
%            saved before the label existed carry implicitly. This matches
%            psyrat_analysis_family and the single-occasion viewer, which open
%            such a result as 'ic'. (psyrat_relsummary does not call this
%            function for a result with no label; it skips its check there and
%            behaves as it did before the check existed.)
%
%Output
% key - the dispatch key, one of:
%   'sing'            for 'ic' (and the missing or empty label)
%   'sing_sserr'      for 'ic_sserrvar'
%   'sing_diff'       for 'ic_diff'
%   'sing_diff_sserr' for 'ic_diff_sserrvar'
%   'trt'             for 'trt'
%   'trt_sserr'       for 'trt_sserrvar'
%   'trt_diff'        for 'trt_diff'
%   ''                for every other label. That covers the splits,
%                     dynamic-reliability and difference-of-differences
%                     families, which psyrat_relsummary does not summarize
%                     (psyrat_report reads those results directly), and any
%                     label PsyRAT does not recognize. Use
%                     psyrat_analysis_family to tell those two cases apart.
%
%A note on parallel data splits: a parallel-splits result is stored under the
%plain label 'ic' or 'trt' with rel.splits = 2, so it maps to 'sing' or 'trt'
%like any other result with that label. Only the nonparallel labels
%('ic_splits', 'trt_splits') map to ''.
%
%Example
% key = psyrat_analysis_key(psyrat_data.rel.analysis);
% if isempty(key)
%     %no psyrat_relsummary route; pass the result to psyrat_report
% end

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

%missing or empty -> the legacy one-facet default ('ic'), the same rule
%psyrat_analysis_family uses; accept char or string
if nargin < 1 || isempty(analysis)
    analysis = 'ic';
end
analysis = char(analysis);

%one case per stored label. The match is exact (case-sensitive), as it is in
%psyrat_analysis_family, because the engine writes these labels in lower case.
switch analysis
    case 'ic'
        key = 'sing';
    case 'ic_sserrvar'
        key = 'sing_sserr';
    case 'ic_diff'
        key = 'sing_diff';
    case 'ic_diff_sserrvar'
        key = 'sing_diff_sserr';
    case 'trt'
        key = 'trt';
    case 'trt_sserrvar'
        key = 'trt_sserr';
    case 'trt_diff'
        key = 'trt_diff';
    otherwise
        %no psyrat_relsummary route for this label
        key = '';
end

end
