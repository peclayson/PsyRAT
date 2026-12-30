function txt = psyrat_versionline(psyrat_data)
%Return the toolbox-version line written into every export header.
%
%txt = psyrat_versionline(psyrat_data)
%
%Every table, viewer and report export prints one header line that names the
%PsyRAT version. Before this helper that line printed only the version stamped
%on the result when the model was fit (psyrat_data.ver). A stored result can be
%opened, re-summarized and exported under a LATER version of the toolbox, and
%the summary and the exported numbers are then computed by the running version,
%not by the one that fit the model. A header that names only the fit version
%cannot tell a reader which code produced the numbers in the file.
%
%This helper therefore returns ONE line that names both versions, each with a
%plain label:
%
%   PsyRAT v<fit> (fit version) / PsyRAT v<running> (version that computed this summary)
%
%and, when the result carries no fit-time stamp (a legacy or externally
%produced result, which the viewer marks '(not recorded)'):
%
%   PsyRAT fit version not recorded / PsyRAT v<running> (version that computed this summary)
%
%WHY ONE HELPER. The line is written at about two dozen sites in the table,
%plotting, viewer and report code. Calling one function from all of them means
%the wording cannot drift between hand-typed copies.
%
%WHY ONE LINE. The existing header line is extended rather than a second line
%added, so the row offsets of every export (where the table starts, which
%header row holds what) stay exactly as they were.
%
%WHY NO COMMA. Several CSV exports write this line with a bare fprintf, not
%through the CSV quoting helper. A comma would split the line across two
%spreadsheet cells, so the two versions are separated by ' / ' instead.
%
%This function only builds text. It changes no field of psyrat_data and has no
%other effect.
%
%Input
% psyrat_data - the toolbox data structure. Only psyrat_data.ver (the fit-time
%   version stamp) is read, and it may be absent or empty.
%
%Output
% txt - the header line, a character row vector.

% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%---- the fit-time version (the stamp written when the model was fit) --------
%psyrat_run and psyrat_startproc write psyrat_data.ver at fit setup. A result
%that lacks it is labeled "not recorded". The viewer (psyrat_startview) fills a
%missing stamp with the literal '(not recorded)' before any export runs, so that
%literal is treated the same way as an absent stamp; otherwise the line would
%read "PsyRAT v(not recorded)".
fitver = '';
if isstruct(psyrat_data) && isfield(psyrat_data,'ver') && ~isempty(psyrat_data.ver)
    fitver = char(string(psyrat_data.ver));
end
if isempty(fitver) || strcmp(fitver,'(not recorded)')
    fitpart = 'PsyRAT fit version not recorded';
else
    fitpart = sprintf('PsyRAT v%s (fit version)', fitver);
end

%---- the running version (the code computing this summary and export) -------
%psyrat_defineversion is the single place the toolbox version is declared. It
%is guarded the same way psyrat_report guarded it before this helper existed,
%so a missing function cannot stop an export: the line then says 'unknown'.
try
    runver = psyrat_defineversion();
catch
    runver = '';
end
if isempty(runver)
    runver = 'unknown';
end
runpart = sprintf('PsyRAT v%s (version that computed this summary)', runver);

%---- one line, both versions -----------------------------------------------
txt = [fitpart ' / ' runpart];

end
