function psyrat_gamma_difftrt_fewocc_console(counts, labels)
%Fit-time few-occasion notice for the Gamma dynamic two-facet difference
%analyses 15/16, printed to the Command Window.
%
%psyrat_gamma_difftrt_fewocc_console(counts, labels)
%
%Input
% counts - the FITTED occasion count of each stratum: the number of distinct
%          occasion levels in that stratum's data (1-by-nstrata). Not the D-study
%          occasion count a summary later projects to.
% labels - the stratum labels, one per stratum (1-by-nstrata cellstr; {'none'}
%          for an ungrouped fit, which, as a single stratum, is not named).
%
%Cases 15 and 16 of psyrat_computevarcomp call this once, after the
%per-stratum data loop and before any model is fitted, under the Gamma family
%only:
%   psyrat_gamma_difftrt_fewocc_console(cellfun(@(w) numel(unique(w.occ2)), ...
%       darray.data), darray.names);
%These are the counts and labels the result then stores as REL.out.nocc and
%REL.out.glabels, so this notice, the viewer line and the export-header notice
%report the same strata.
%
%What it prints. One notice per call, with fprintf (not warning(), so
%warning-free tests are not tripped), when at least one stratum has fewer than
%five fitted occasion levels; nothing otherwise. Five is a precautionary
%disclosure threshold, not an empirical boundary. The count validation, the
%stratum naming and the text come from psyrat_gamma_difftrt_fewocc, the source
%of the viewer line and the export-header notice. A count that cannot be read
%prints nothing here: at fit time the counts come from the data just prepared,
%so an unreadable count would be a defect of the caller, and the stored result
%then carries the unavailable disclosure in its viewer and headers.
%
%It prints once per call of the estimation function, as the Gaussian
%test-retest few-occasion note in psyrat_computevarcomp does, so an automatic
%refit, which calls the estimation function again, prints it again. It
%prints unconditionally, like the progress lines around it ('verbose' governs
%only the CmdStan iteration output).
%
%Never raises: the estimation must not stop because a notice could not be
%printed.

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

try
    if nargin < 2
        labels = {};
    end
    if nargin < 1
        return;
    end
    F = psyrat_gamma_difftrt_fewocc(counts, labels);
    if ~isempty(F.console)
        %'%s' keeps any % or \ in a stratum label literal.
        fprintf('\n%s\n', F.console);
    end
catch
    %A notice is never worth stopping a fit for.
end
end
