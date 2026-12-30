function nev = psyrat_diff_event_counts(id2,evmask,groupname,eventnames)
%Per-event median trial counts for one group of a two-event difference design
%
% nev = psyrat_diff_event_counts(id2,{meas1,meas2},groupname,REL.diff_names)
%
%The dynamic difference-score cases of psyrat_computevarcomp (12 and 13) store
% a scalar reference count, REL.out.ntrials, that divides each participant's
% total row count by the number of events. That scalar is the per-event n'
% only when the two events are equally replicated. Difference designs are
% routinely unbalanced (for example error versus correct trials), and there
% the scalar is the count of neither event. This function returns the count
% of each event separately, so the typical-person reference surface can be
% evaluated at the n' each event actually has. The result is stored as one
% column of REL.out.ntrials_ev, alongside (not instead of) REL.out.ntrials.
%
%Cases 15 and 16 (test-retest) pass the index of the participant by occasion
% cell in place of id2. The medians are then over these cells: trials per
% participant and occasion (G214).
%
%The function was moved out of case 12, where the same lines served the gamma
% arm only, so that case 13 and the Gaussian arms use one implementation
% (ledger G148 and G159).
%
%Required Inputs:
% id2 - participant index for every row of the group's data (positive
%  integers, one per observation; the engine's darray.data{i}.id2)
% evmask - 1 x nevent cell array of logical column vectors, one per event,
%  marking the rows the model treats as that event. Pass the masks that
%  built the design matrix, so the counts cannot disagree with the fit
%  (REL.diff_names is not label-normalized, so a second strcmp could)
% groupname - label of the group, used only in the error message
% eventnames - 1 x nevent cell array of event labels, used only in the error
%  message
%
%Output:
% nev - nevent x 1 vector. nev(e) is the median, over the participants who
%  contribute at least one row of event e, of that participant's number of
%  event-e rows, rounded to the nearest integer
%
%Assumptions worth knowing:
% - Participants with no rows for an event are left out of that event's
%   median. accumarray zero-fills absent ids, and keeping the zeros would
%   pull the median toward 0.
% - The count is a median across participants, so it describes a typical
%   participant. It is not any one participant's count; the per-participant
%   read-out of analysis 13 uses each participant's own counts instead.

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

nevent = numel(evmask);
nev = zeros(nevent,1);

for ev = 1:nevent
    %count rows per participant WITHIN this event, then keep only the
    %participants who actually contribute the event
    cnt = accumarray(id2(evmask{ev}),1);
    cnt = cnt(cnt > 0);

    %an event with no rows in this group makes median([]) = NaN, and the
    %consumer's max(1,NaN) returns 1 (two-input max omits NaN), so the
    %surface would be reported at n' = 1 for that event with no warning.
    %Fail loudly instead: the fit itself is degenerate (a zero column in X
    %leaves that event's intercept unidentified).
    if isempty(cnt)
        error('varargin:diffeventrows',...
            ['WARNING: group ''%s'' has no rows for event ''%s'', so '...
            'its per-event trial count is undefined.\nHow to fix: '...
            'ensure every group contributes both difference-score '...
            'events, or drop the group before estimation.\n'],...
            char(string(groupname)),...
            char(string(eventnames{ev})));
    end

    nev(ev) = round(median(cnt));
end

end
