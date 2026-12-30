function h = psyrat_restricted_figure_note(fig, analysis, family)
%PSYRAT_RESTRICTED_FIGURE_NOTE Put the RESTRICTED design-maturity note on an
% output figure of the three gamma two-facet designs (analyses 14, 25 and 27
% under the gamma family, location-scale and log-nu alike), and return its
% handle. For every other figure it returns [] and changes nothing.
%
%   h = psyrat_restricted_figure_note(fig, analysis, family)
%
% fig      - the output figure: the dynamic surface of psyrat_dynrelplot (14,
%            27) or a subject plot of psyrat_ssrelplot (25)
% analysis - the result's rel.analysis label
% family   - the result's rel.family; only 'gamma' qualifies
%
% WHAT IT ADDS.
%  (1) A band ABOVE the panels holding a graphics TEXTBOX annotation, Tag
%      'psyrat_restricted_disclosure', with the saved-figure note R.figure of
%      psyrat_gamma_twofacet_restriction (the one text source). It is an
%      annotation, not a uicontrol, because exportgraphics drops UI components
%      from PNG and PDF exports; print/saveas and savefig keep annotations.
%  (2) UserData.design_maturity, a struct with label, analysis, family, text
%      and source, added beside whatever UserData the figure already carries
%      (the dynamic figure's dynrel/summary fields stay as they are), so a
%      saved FIG keeps the note in machine-readable form. A figure whose
%      UserData is not a scalar struct keeps it untouched.
%
% GEOMETRY. The figure grows by the band's height with its top edge fixed on
% screen. Every axes and every existing annotation keeps its pixel size and
% its distance from the figure's bottom edge, and uicontrols (pixel units, such
% as the surface figure's Save button) do not move. So panels, titles, axis
% labels, captions and buttons keep their layout, and the band sits above
% them. Colorbars follow their axes. The band is sized for the default figure
% sizes (950 x 520 and 900 x 450 px) at 10 pt; long text, another screen DPI or
% a narrower window can crowd it, so the rendered figure is read in the native
% look.
%
% GATE. Exact label AND the gamma family. The analysis labels nest as prefixes
% of one another (see psyrat_gamma_twofacet_restriction), so a prefix or
% contains test would put the note on a design it does not describe; the
% Gaussian arms of the same designs, the one-facet gamma dynamic designs and
% every other design are left unchanged.
%
% See also PSYRAT_GAMMA_TWOFACET_RESTRICTION, PSYRAT_DYNRELPLOT, PSYRAT_SSRELPLOT.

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

h = [];

%---- gate: gamma family AND an exact Restricted label -------------------------
if ~(ischar(analysis) || (isstring(analysis) && isscalar(analysis))) || ...
        ~(ischar(family) || (isstring(family) && isscalar(family)))
    return;
end
analysis = char(analysis);
R = psyrat_gamma_twofacet_restriction();
if ~strcmpi(strtrim(char(family)), 'gamma') || ~any(strcmp(analysis, R.designs))
    return;
end

h = psyrat_figure_top_note(fig, R.figure, 'psyrat_restricted_disclosure');

%---- the machine-readable record for a saved FIG ------------------------------
ud = get(fig, 'UserData');
if isempty(ud)
    ud = struct();
end
if isstruct(ud) && isscalar(ud)
    ud.design_maturity = struct('label', R.label, 'analysis', analysis, ...
        'family', 'gamma', 'text', R.figure, ...
        'source', 'psyrat_gamma_twofacet_restriction');
    set(fig, 'UserData', ud);
end

end
