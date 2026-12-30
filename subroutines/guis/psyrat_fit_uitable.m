function figwidth = psyrat_fit_uitable(t, figwidth, scrollbarAllowance)
%Fit a classic results table and its pixel-based figure to the header text.
%The configured column widths and figure width are the calibrated minima.
%Call before placing other controls that use the returned figure width.
%
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

fig = ancestor(t, 'figure');
columnWidths = cell2mat(get(t, 'ColumnWidth'));
headers = cellstr(get(t, 'ColumnName'));

%G104: classic table headers render bold at about 9 pt. The 24 px allowance
%covers the cell inset, the measured proxy error and a little headroom.
%Use the table's effective font. A missing text extent keeps the base width.
probe = uicontrol(fig, 'Style', 'text', 'FontName', get(t, 'FontName'), ...
    'FontUnits', 'points', 'FontSize', 9, 'FontWeight', 'bold', ...
    'Units', 'pixels', 'Position', [1 1 4000 40], 'Visible', 'off', 'CreateFcn', '');
cleanup = onCleanup(@() delete(probe)); %#ok<NASGU>
for col = 1:numel(headers)
    lines = strsplit(headers{col}, '|');
    for line = 1:numel(lines)
        set(probe, 'String', lines{line});
        extent = get(probe, 'Extent');
        textWidth = extent(3);
        if isfinite(textWidth) && textWidth > 0
            columnWidths(col) = max(columnWidths(col), ceil(textWidth) + 24);
        end
    end
end
set(t, 'ColumnWidth', num2cell(columnWidths));

%Keep both margins and 20 px of grid slack. On a narrow screen preserve
%the column widths and let the classic table scroll horizontally.
tablePosition = get(t, 'Position');
margins = 2 * tablePosition(1);
neededWidth = sum(columnWidths) + margins + 20 + scrollbarAllowance;
fittedWidth = psyrat_fitfigwidth(max(figwidth, neededWidth));
if fittedWidth ~= figwidth
    figurePosition = get(fig, 'Position');
    figurePosition(3) = fittedWidth;
    set(fig, 'Position', figurePosition);
    tablePosition(3) = fittedWidth - margins;
    set(t, 'Position', tablePosition);
end
figwidth = fittedWidth;
end
