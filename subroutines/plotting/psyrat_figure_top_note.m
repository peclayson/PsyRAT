function h = psyrat_figure_top_note(fig, text, tag)
%PSYRAT_FIGURE_TOP_NOTE Add an exportable note above the existing figure contents.
h = [];
if isempty(text)
    return
end

%---- wrap the note to the figure width ----------------------------------------
oldunits = get(fig, 'Units');
set(fig, 'Units', 'pixels');
restoreUnits = onCleanup(@() set(fig, 'Units', oldunits));
%G125: draw first, so what follows sees the as-drawn layout. Undrawn subplot
%axes still hold subplot's default boxes, about 16 px taller than drawn ones.
%'nocallbacks' keeps queued callbacks from running mid-construction.
drawnow('nocallbacks');
pos = get(fig, 'Position');
maxchars = max(40, floor(0.96 * pos(3) / 8));   %about 8 px per character at 10 pt
lines = local_wrap(text, maxchars);
linepx = 17;                                   %line pitch for 10-pt text
band = numel(lines) * linepx + 12;             %pixels added above the panels

%---- grow the figure upward and keep every axes' and annotation's pixel geometry
%G125: the axes and the existing textbox annotations ride the resize in PIXEL
%units, which hold their size and their distance from the figure's bottom edge
%while the figure grows at the top. They are then handed back in normalized
%units. Nothing is drawn between the two unit
%changes: a draw while they are in pixels let subplot re-lay out the panels
%(G125 probe 3, variant C). The former rescale of normalized positions moved
%titles by 0.84 px even after a draw (variants R1 and A).
%Each axes is first pinned at its as-drawn box by an explicit pixel Position
%write: an axes left to subplot's automatic layout was re-fitted over the whole
%grown window by later native window size events, which put the note over the
%top title.
oldh = pos(4);
newh = oldh + band;
axs = findall(fig, 'Type', 'axes');
everything = findall(fig);
notes = everything(arrayfun(@(o) isa(o, 'matlab.graphics.shape.TextBox'), everything));
%the hand-back is an onCleanup, so an error during the resize cannot leave them
%in pixels; clearing it right after the resize runs it at that point
toNormalized = onCleanup(@() local_set_normalized(axs, notes));
for k = 1:numel(axs)
    p = getpixelposition(axs(k));
    set(axs(k), 'Units', 'pixels');
    set(axs(k), 'Position', p);
end
if ~isempty(notes); set(notes, 'Units', 'pixels'); end
% Normalized table controls must also keep their existing pixel positions.
controls = findall(fig, '-regexp', 'Type', '^(uicontrol|uitable)$');
controlUnits = arrayfun(@(item) get(item,'Units'), controls, 'UniformOutput', false);
restoreControls = onCleanup(@() local_restore_controls(controls, controlUnits));
for k = 1:numel(controls)
    set(controls(k), 'Units', 'pixels');
end
set(fig, 'Position', [pos(1) pos(2)-band pos(3) newh]);
clear toNormalized restoreControls

%---- the note itself ------------------------------------------------------------
h = annotation(fig, 'textbox', [0.02 (oldh + 4)/newh 0.96 (band - 8)/newh], ...
    'String', lines(:), 'Tag', tag, 'FontSize', 10, ...
    'Interpreter', 'none', 'EdgeColor', 'none', 'Margin', 2, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
    'FitBoxToText', 'off');

%G125: settle the layout now, with everything back in normalized units and
%this figure still the one being built. Left undrawn, a subplot panel could be
%re-fitted to the whole grown figure at a later draw, after the caller had
%opened another figure: the one-group analysis-25 panel went from 366.75 to
%418.10 px (subplot's default box in the 513 px window) in
%TestRestrictedFigureDisclosure, GREEN2. Never drawn while in pixels (see above).
drawnow('nocallbacks');
end

function local_set_normalized(varargin)
%Hand the axes and annotations back in normalized units (G125), on success
%and on error alike. Normalized is the units this helper has always left them
%in; it does not restore any other prior setting.
for k = 1:numel(varargin)
    h = varargin{k};
    h = h(isgraphics(h));
    if ~isempty(h); set(h, 'Units', 'normalized'); end
end
end

function out = local_wrap(str, maxchars)
%Greedy word wrap by character count. A character count is not a pixel width,
%so the rendered figure is read in the native look.
words = strsplit(str, ' ');
out = {};
cur = '';
for k = 1:numel(words)
    if isempty(cur)
        cand = words{k};
    else
        cand = [cur ' ' words{k}];
    end
    if numel(cand) > maxchars && ~isempty(cur)
        out{end + 1} = cur; %#ok<AGROW>
        cur = words{k};
    else
        cur = cand;
    end
end
if ~isempty(cur)
    out{end + 1} = cur;
end
end

function local_restore_controls(controls, units)
for k = 1:numel(controls)
    if isgraphics(controls(k))
        set(controls(k), 'Units', units{k});
    end
end
end
