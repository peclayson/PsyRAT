function fh = psyrat_dynrelplot(summary,varargin)
%Plot the dynamic/conditional reliability surface (Rast & Clayson, analysis 11).
%
% fh = psyrat_dynrelplot(summary,'gcoeff',2,'cutoff',.70)
%
%For one dimension the reliability G(z)/D(z) is drawn as a curve over the
%standardized predictor with a shaded credible band, one subplot per
%group/event stratum. For two dimensions the point-estimate surface is drawn as
%a filled contour over the two standardized predictors, one subplot per stratum.
%
%For the subject-level variants (any stratum carrying a per-participant
%ssrel_table: the dynamic difference designs 13/19/21, their two-facet siblings,
%the subject-level non-difference designs 26/27, and the DoD designs 28/29 in
%either family) the curve/surface is a population reference and each
%participant's own phi at their own standardized dimension value is overlaid
%as a point. WHICH reference depends on the design: the Gaussian and
%difference/DoD surfaces are the typical-person reference, while the gamma
%non-difference surfaces (11/26/14/27) are the explicit Q9 surface target the
%summary was built with - the population-marginal primary by default or the
%typical-person companion - named in a caption and retained, with the rest of
%the summary's gamma_target contract, in the figure's UserData (so a saved FIG
%reopens to the exact target it was drawn at).
%
%Inputs
% summary - struct from psyrat_dynrel_summary.
%
%Optional Inputs
% gcoeff - 1 = dependability D(z) (absolute), 2 = generalizability G(z)
%          (relative; default, matching Rast's dynamic G_t).
% cutoff - optional reference reliability value drawn as a horizontal line
%          (one dimension) or a highlighted contour level (two dimensions).
%          Default [] (none).
% rel    - optional (Gamma 15/16): the result the summary was made from
%          (psyrat_data.rel). A validated label of the summary is printed in
%          the caption ONLY with rel given and while the resolver says it may
%          still be printed for that result as it and the installed code are
%          now (psyrat_gamma_difftrt_qualification 'label_current', asked
%          once when the figure is drawn and again by the Save figure button
%          just before it exports, which redraws the caption when the answer
%          changed). With rel omitted, the caption gives the estimand and the
%          measured evidence for the plotted coefficient, without an
%          analysis-wide label. The viewer always passes it. rel is kept outside the
%          figure, with the figure's handle, so a saved FIG does not carry
%          it; a copy or a FIG reopened while the original is open finds the
%          same result, and closing such a copy leaves the original's entry
%          (review of f807153, minor 3).
%
%Output
% fh - figure handle (Tag 'psyrat_output').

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

gcoeff = psyrat_opt(varargin,'gcoeff',2);
cutoff = psyrat_opt(varargin,'cutoff',[]);
gdt_rel = psyrat_opt(varargin,'rel',[]);
if ~any(gcoeff == [1 2])
    error('varargin:gcoeff','WARNING: gcoeff is invalid. Valid values are 1 or 2\n');
end

if gcoeff == 1
    coefffield = 'D'; ylbl = 'Dependability'; pref = 'Dynamic Dependability';
else
    coefffield = 'G'; ylbl = 'Generalizability'; pref = 'Dynamic Generalizability';
end

gamma29 = psyrat_gamma29_check(summary);
ndim = summary.ndim;
nstrata = numel(summary.strata);
fsize = 16;
if gamma29
    % Resolve every disclosure before opening a figure or drawing any data.
    lines = psyrat_gamma29_lines(summary,'plot');
    if ndim == 1
        lines{end+1} = sprintf(['Shading or isolated vertical bars give the %.4g%% ' ...
            'interval where both bounds are available.'],100*summary.ci);
    end
    gamma29Caption = strjoin(lines,' ');
end

%subplot grid
xplots = ceil(sqrt(nstrata));
yplots = ceil(nstrata / xplots);

fh = figure;
fh.Tag = 'psyrat_output';
set(gcf,'NumberTitle','Off');
fh.Position = [125 500 950 520];
set(gcf,'Name',sprintf('%s as a function of the dimension(s)',pref));

dim1lab = sprintf('%s (standardized)',char(string(summary.dim_names{1})));

for s = 1:nstrata
    st = summary.strata(s);
    coeff = st.(coefffield);
    subplot(yplots,xplots,s);
    if gamma29
        tab = st.ssrel_table;
        if gcoeff == 1; sp = tab.dep_pt; else; sp = tab.gen_pt; end
        % Never give an unavailable point a marker, even a 2D marker with
        % NaN color data. The surface and individuals have separate counts.
        showPoint = isfinite(sp);
        showSurface = any(isfinite(coeff.pt(:)));
    end

    if ndim == 1
        z = st.z1(:)';
        pt = coeff.pt(:)'; ll = coeff.ll(:)'; ul = coeff.ul(:)';
        %shaded credible band
        if gamma29
            hold on;
            local_gamma29_band(z,ll,ul);
        else
            patch([z fliplr(z)],[ll fliplr(ul)],[0.3 0.5 0.9],...
                'FaceAlpha',0.20,'EdgeColor','none'); hold on;
        end
        if ~gamma29 || showSurface
            plot(z,pt,'Color',[0.10 0.25 0.65],'LineWidth',2);
        end
        ylim([0 1]);
        if ~gamma29 || numel(z) > 1; xlim([min(z) max(z)]); end
        if gamma29
            % Finite flagged quantiles can fall outside [0,1]. Do not
            % visually truncate them to the ordinary coefficient range.
            shown = [ll ul pt sp(:)'];
            shown = shown(isfinite(shown));
            ylim([min([0 shown]) max([1 shown])]);
        end
        set(gca,'fontsize',fsize);
        %the dimension name is user text (a column header), so it is printed
        %literally like the event and group names (Interpreter none)
        xlabel(dim1lab,'FontSize',fsize,'Interpreter','none');
        ylabel(ylbl,'FontSize',fsize);
        if ~isempty(cutoff)
            psyrat_addhline(cutoff,'Color','b','LineStyle',':');
        end
        %subject-level overlay: each participant's phi at their own z
        if gamma29
            if any(showPoint)
                scatter(tab.z1(showPoint),sp(showPoint),36,[0.85 0.33 0.10],'filled',...
                    'MarkerEdgeColor','k','MarkerFaceAlpha',0.70);
            end
        elseif isfield(st,'ssrel_table') && ~isempty(st.ssrel_table)
            tab = st.ssrel_table;
            if gcoeff == 1; sp = tab.dep_pt; else; sp = tab.gen_pt; end
            scatter(tab.z1,sp,36,[0.85 0.33 0.10],'filled',...
                'MarkerEdgeColor','k','MarkerFaceAlpha',0.70);
        end
    else
        z1 = st.z1(:)'; z2 = st.z2(:)';
        %point-estimate surface; rows index z1, cols index z2 -> transpose so
        %x = z1, y = z2 in the image.
        if gamma29 && ~showSurface
            % No interpolated substitute for the missing mean surface.
            hold on;
            xlim([min(z1) max(z1)]); ylim([min(z2) max(z2)]);
            if ~any(showPoint)
                text(0.5,0.5,'No reportable point estimates','Units','normalized', ...
                    'HorizontalAlignment','center');
            end
        else
            contourf(z1,z2,coeff.pt',12,'LineColor','none'); hold on;
        end
        clim([0 1]); colormap(parula);
        if ~gamma29 || showSurface || any(showPoint)
            cb = colorbar; cb.Label.String = ylbl; cb.Label.FontSize = fsize-2;
        end
        set(gca,'fontsize',fsize);
        xlabel(dim1lab,'FontSize',fsize,'Interpreter','none');
        ylabel(sprintf('%s (standardized)',char(string(summary.dim_names{2}))),...
            'FontSize',fsize,'Interpreter','none');
        if ~isempty(cutoff) && (~gamma29 || showSurface)
            contour(z1,z2,coeff.pt',[cutoff cutoff],'Color','w',...
                'LineWidth',2,'LineStyle','--');
        end
        %subject-level overlay: each participant at their own (z1,z2), colored
        %by phi on the same scale as the reference surface.
        if gamma29
            if any(showPoint)
                scatter(tab.z1(showPoint),tab.z2(showPoint),40,sp(showPoint), ...
                    'filled','MarkerEdgeColor','k');
            end
        elseif isfield(st,'ssrel_table') && ~isempty(st.ssrel_table)
            tab = st.ssrel_table;
            if gcoeff == 1; sp = tab.dep_pt; else; sp = tab.gen_pt; end
            scatter(tab.z1,tab.z2,40,sp,'filled','MarkerEdgeColor','k');
        end
    end

    %n' annotation; the trial + occasion two-facet variant also carries an
    %occasion n' (st.nocc), shown alongside the trial n'.
    %The gamma difference variant (and since G148 the Gaussian non-concurrent
    %one, when a pair is resolved) carries PER-EVENT n' (st.obs_ev = [n1 n2]) and
    %computes the surface at those exact counts, so show both when they differ -
    %the scalar st.obs is their mean and would name a count neither event has.
    if isfield(st,'obs_ev') && numel(st.obs_ev) == 4
        %DoD variants: all four per-cell counts (their mean rarely names a
        %count any cell has)
        nstr = sprintf('n''=%d/%d/%d/%d',st.obs_ev(1),st.obs_ev(2),...
            st.obs_ev(3),st.obs_ev(4));
        if gamma29
            nstr = sprintf('Trials %s, visits %s',mat2str(st.obs_ev),mat2str(st.nocc_ev));
        elseif isfield(st,'nocc') && ~isempty(st.nocc)
            nstr = sprintf('%s, occ=%d',nstr,st.nocc);
        end
    elseif isfield(st,'obs_ev') && numel(st.obs_ev) == 2 && st.obs_ev(1) ~= st.obs_ev(2)
        nstr = sprintf('n''=%d/%d',st.obs_ev(1),st.obs_ev(2));
        if isfield(st,'nocc') && ~isempty(st.nocc)
            nstr = sprintf('%s, occ=%d',nstr,st.nocc);
        end
    elseif isfield(st,'nocc') && ~isempty(st.nocc)
        nstr = sprintf('n''=%d, occ=%d',st.obs,st.nocc);
    else
        nstr = sprintf('n''=%d',st.obs);
    end
    ttl = st.label;
    if gamma29
        if ~strcmpi(ttl,'none')
            nstr = sprintf('%s. %s',strrep(char(string(ttl)),'_;_',' / '),nstr);
        end
        title(nstr,'FontSize',max(10,16-2*xplots),'Interpreter','none');
    elseif ~strcmpi(ttl,'none')
        ttl = strrep(ttl,'_;_',' / ');
        title(sprintf('%s (%s)',ttl,nstr),'FontSize',fsize+2,...
            'Interpreter','none');
    else
        title(nstr,'FontSize',fsize+2);
    end
    hold off;
end

%One caption per figure, including equal-count and multistratum plots.
if isfield(summary,'paired_gamma_caption')
    label=summary.paired_gamma_caption;
    axs=findobj(fh,'Type','axes');
    %The outer position, so that MATLAB keeps the room of a color bar.
    for j=1:numel(axs)
        pos=axs(j).OuterPosition;
        axs(j).OuterPosition=[pos(1) pos(2)+.08 pos(3) max(.05,pos(4)-.08)];
        %Several panels with color bars are narrow. The toolbar button of the
        %axes would cover the end of the title. Zoom and pan stay in the menu.
        if ndim==2 && numel(axs)>1 && ~isempty(axs(j).Toolbar)
            axs(j).Toolbar.Visible='off';
        end
    end
    %Right of the 'Save figure' button, as the target caption below.
    annotation(fh,'textbox',[.19 .005 .80 .055],'String',label, ...
        'EdgeColor','none','Interpreter','none','Tag','psyrat_shared_pair_caption');
end

%Q9/Q8: the gamma non-difference designs carry an explicit target contract on
%the summary. Name the surface target (and, for subject designs, the subject
%remainder scheme) ON the figure, and retain the contract plus the plotting
%inputs in UserData so a saved FIG reopens to the exact target it was drawn
%at. Presence-keyed on summary.gamma_target: every other design's figure is
%unchanged. The caption is part of the figure and IS captured by the export.
meta = struct('gcoeff',gcoeff,'cutoff',cutoff,'ndim',ndim,'ci',summary.ci);
if isfield(summary,'gamma_difftrt_target') && ~isempty(summary.gamma_difftrt_target)
    meta.gamma_difftrt_target = summary.gamma_difftrt_target;
    if strcmp(summary.gamma_difftrt_target.surface_target,'typical_person')
        obslabel = 'typical-person observation variance';
    else
        obslabel = 'population-marginal observation variance';
    end
    %Second review of 0ca2128, finding 2: the caption is built by
    %local_gdt_caption, which prints a validated label only with REL given
    %and a true answer of the resolver's 'label_current' service (asked
    %once here); the Save figure button asks again just before it exports.
    caption = local_gdt_caption(summary,obslabel,gdt_rel,gcoeff);
    meta.surface_target = summary.gamma_difftrt_target.surface_target;
    meta.strata = struct('label',{summary.strata.label},...
        'obs',{summary.strata.obs},'obs_ev',{summary.strata.obs_ev},...
        'nocc',{summary.strata.nocc});
    fh.UserData = struct('dynrel',meta,'summary',summary);
    %Room for the caption: the first two estimand lines keep exactly the
    %former 0.09 shift and 0.075 box; each further line (unit 9b, a validated
    %label only) adds 0.045 and 0.0375.
    extra = numel(caption) - 2;
    axs = findobj(fh,'Type','axes');
    for k = 1:numel(axs)
        pos = get(axs(k),'Position');
        set(axs(k),'Position',[pos(1) pos(2)+0.09+0.045*extra pos(3) ...
            max(pos(4)-0.09-0.045*extra,0.05)]);
    end
    %Start to the right of the Save figure button.
    annotation(fh,'textbox',[0.19 0.015 0.80 0.075+0.0375*extra], 'String',caption, ...
        'EdgeColor','none','Interpreter','none','FontSize',9, ...
        'VerticalAlignment','bottom','Margin',2, ...
        'Tag','psyrat_gamma_difftrt_caption');
    %(finding 2) what the Save figure button needs to ask again: the lines
    %the caption added, and the result, held OUTSIDE the figure (a saved FIG
    %would otherwise carry every draw of REL). The entry keeps this figure's
    %handle and is removed only when THIS figure is deleted: a copy or a FIG
    %reopened while this figure is open finds the same result, and closing
    %it does not remove this figure's entry; once this figure is closed, a
    %reopened FIG finds none and exports the caption without a maturity label
    %(review of f807153, minor 3).
    fh.UserData.dynrel.gdt_caption_extra = extra;
    gdt_id = char(java.util.UUID.randomUUID().toString());
    fh.UserData.dynrel.gdt_rel_id = gdt_id;
    if ~isempty(gdt_rel)
        local_rel_store('put',gdt_id,gdt_rel,fh);
        set(fh,'DeleteFcn',@(src,~) local_rel_store('remove',gdt_id,[],src));
    end
end
if isfield(summary,'gamma_target') && ~isempty(summary.gamma_target)
    gt = summary.gamma_target;
    meta.gamma_target = gt;
    meta.surface_target = gt.surface_target;
    if strcmp(gt.surface_target,'typical_person')
        sname = 'TYPICAL-PERSON companion (zero person effects)';
    else
        sname = 'POPULATION-MARGINAL primary';
    end
    cap = {sprintf('Surface: %s; %s; surface n'' %s.', sname, ...
        gt.parameterization, strrep(gt.surface_count_source,'_',' '))};
    if ~strcmp(gt.subject_target,'not_applicable')
        if strcmp(gt.remainder_scheme,'legacy_observation_only_v1')
            meanLabel = 'population mean components';
            if strcmp(gt.subject_scheme_source,'explicit_override')
                sch = 'LEGACY observation-only (explicitly requested; R omitted)';
            else
                sch = 'LEGACY observation-only (unstamped result, not migrated; R omitted)';
            end
        else
            meanLabel = 'population mean components and remainder';
            sch = gt.remainder_scheme;
        end
        cap{end+1} = sprintf(['Points: mixed population/person target (%s ' ...
            'at own z; own effects in the ' ...
            'observation variance only); n'' %s; scheme %s.'], ...
            meanLabel, strrep(gt.count_source,'_',' '), sch);
    end
    %The caption must survive exportgraphics, which excludes UI components
    %(a uicontrol caption was silently dropped from the saved PNG/PDF), so it
    %is a GRAPHICS annotation, not a uicontrol. Reserve a bottom band for it
    %by lifting every axes of this figure (the x-labels stay inside the
    %axes' own margin above the band); only gamma non-difference figures are
    %touched. Annotations live in the figure's annotation pane, so look them
    %up with findall(fh,'Tag',...), not findobj.
    band = 0.09;
    axs = findobj(fh,'Type','axes');
    for k = 1:numel(axs)
        p = get(axs(k),'Position');
        set(axs(k),'Position',[p(1) p(2)+band p(3) max(p(4)-band,0.05)]);
    end
    annotation(fh,'textbox',[0.19 0.004 0.80 band-0.005],'String',cap,...
        'Tag','psyrat_dynrel_target_caption','FontSize',9,...
        'Interpreter','none','EdgeColor','none','Margin',2,...
        'HorizontalAlignment','left','VerticalAlignment','bottom',...
        'FitBoxToText','off');
    %per-stratum counts the surface was evaluated at (the title shows them;
    %the UserData keeps them machine-readable). UserData is written for the
    %gamma non-difference figures only, so every other design's FIG is
    %byte-unchanged.
    meta.strata = struct('label',{summary.strata.label},...
        'obs',{summary.strata.obs},'obs_ev',{summary.strata.obs_ev},...
        'nocc',{summary.strata.nocc});
    %the full summary rides along too: it holds posterior SUMMARIES only
    %(surfaces, component tables, per-participant tables, the target
    %contract), never raw draws, so a saved FIG can be reopened and its
    %numbers, target, counts and subjects compared exactly.
    fh.UserData = struct('dynrel',meta,'summary',summary);
end
if gamma29
    psyrat_figure_top_note(fh,gamma29Caption,'psyrat_gamma29_caption');
    % Retain grid metadata without attaching participant IDs to the figure.
    meta.strata = struct('label',{summary.strata.label}, ...
        'obs_ev',{summary.strata.obs_ev},'nocc_ev',{summary.strata.nocc_ev}, ...
        'invalid_frac',{summary.strata.invalid_frac}, ...
        'gd_mean_status',{summary.strata.gd_mean_status}, ...
        'dod_flags',{summary.strata.dod_flags});
    meta.gamma29 = summary.gamma29;
    fh.UserData = struct('dynrel',meta);
end
local_d_figure_note(fh,summary,gdt_rel,gcoeff);
%Gamma analysis 20 is not to be reported (G181). Only REL names the family.
notice = psyrat_gamma20_notice(gdt_rel);
if ~isempty(notice)
    psyrat_figure_top_note(fh,notice,'psyrat_gamma20_notice');
end
if isfield(summary,'coefficient') && ~isempty(summary.coefficient)
    %which test-retest coefficient the viewer selected (G187)
    psyrat_figure_top_note(fh,['Reliability coefficient: ' summary.coefficient], ...
        'psyrat_trt_coefficient_note');
end
savepos = [10 10 160 28];
%A caption at the bottom has already made room for the button (its panels
%were lifted above). Gamma 21 has its own block below.
hasBottomCaption = isfield(meta,'gamma_target') || ...
    isfield(meta,'gamma_difftrt_target') || isfield(summary,'paired_gamma_caption');
if ~hasBottomCaption && ~isfield(summary,'ssrho')
    % Reserve the button row below the rendered ticks and dimension labels.
    % Keep each panel's top fixed under the count title and both notes.
    drawnow('nocallbacks');
    panels = findobj(fh,'Type','axes');
    for k = 1:numel(panels)
        ax = panels(k);
        units = ax.Units;
        ax.Units = 'pixels';
        p = ax.Position;
        lift = savepos(2)+savepos(4)+10 - (p(2)-ax.TightInset(2));
        if lift > 0 && lift < p(4)
            ax.Position = [p(1) p(2)+lift p(3) p(4)-lift];
        end
        ax.Units = units;
    end
end
if isfield(summary,'ssrho')
    %Leave room below the tick labels and x-axis label for the save button.
    %Keep the top of the one Gamma 21 axes fixed for the caption above it.
    drawnow('nocallbacks');
    ax = findobj(fh,'Type','axes');
    units = ax.Units;
    ax.Units = 'pixels';
    p = ax.Position;
    inset = ax.TightInset;
    bottom = max(p(2),savepos(2)+savepos(4)+10+inset(2));
    ax.Position = [p(1) bottom p(3) p(2)+p(4)-bottom];
    ax.Units = units;

    %Gamma analysis 21 reports no curve over the moderator: the panel holds the
    %participants' own coefficients only, and nothing at all when a stage of
    %the fit failed. The figure says so itself, in the words of the export
    %headers (psyrat_gamma_ssrho_lines). Presence-keyed on summary.ssrho, so
    %every other design's figure is unchanged.
    psyrat_figure_top_note(fh,strjoin(psyrat_gamma_ssrho_lines(summary,'figure')',' '), ...
        'psyrat_gamma_ssrho_caption');
end
if isfield(meta,'gamma_target')
    %Analyses 14 and 27 retain the Restricted band above all their content.
    psyrat_restricted_figure_note(fh,meta.gamma_target.analysis,'gamma');
end

%offer a one-click figure export (PNG/PDF) for parity with the standard viewers.
%The button is hidden during export so it is not captured in the saved image.
uicontrol(fh,'Style','push','String','Save figure (PNG/PDF)',...
    'Units','pixels','Position',savepos,...
    'Callback',@(src,~) local_savefig(fh,src));

end

function local_gamma29_band(z,ll,ul)
% One polygon containing a NaN can lose the entire band. Keep every
% contiguous run, without interpolating across an undefined grid point.
defined = isfinite(ll) & isfinite(ul);
edges = diff([false defined false]);
first = find(edges == 1);
last = find(edges == -1) - 1;
for k = 1:numel(first)
    idx = first(k):last(k);
    if isscalar(idx)
        line([z(idx) z(idx)],[ll(idx) ul(idx)],'Color',[0.3 0.5 0.9], ...
            'LineWidth',2,'Marker','.','Tag','psyrat_gamma29_interval');
    else
        patch([z(idx) fliplr(z(idx))],[ll(idx) fliplr(ul(idx))],[0.3 0.5 0.9], ...
            'FaceAlpha',0.20,'EdgeColor','none','Tag','psyrat_gamma29_interval');
    end
end
end

function local_d_figure_note(fh,summary,rel,gcoeff)
if gcoeff ~= 1 || ~isempty(findall(fh,'Tag','psyrat_d_occasion_notice'))
    return
end
if isfield(summary,'d_occasion_notice')
    notice = summary.d_occasion_notice;
else
    notice = local_legacy_d_notice(summary,rel);
end
psyrat_figure_top_note(fh,notice,'psyrat_d_occasion_notice');
end

function note = local_legacy_d_notice(summary,rel)
%When redrawing an older summary, use its saved selector when available.
%Its plotted n' never tells us how many occasion levels were fitted.
if isempty(rel)
    for name = {'gamma_difftrt_target','gamma_target'}
        if isfield(summary,name{1}) && isstruct(summary.(name{1})) && ...
                isfield(summary.(name{1}),'analysis')
            rel = struct('analysis',summary.(name{1}).analysis);
            break
        end
    end
end
rt = [];
if isfield(summary,'reltype')
    rt = summary.reltype;
elseif isfield(summary,'gamma_difftrt_label') && isstruct(summary.gamma_difftrt_label) && ...
        isfield(summary.gamma_difftrt_label,'selection') && ...
        isfield(summary.gamma_difftrt_label.selection,'reltype')
    rt = summary.gamma_difftrt_label.selection.reltype;
end
if isnumeric(rt) && isscalar(rt) && any(rt == [1 2 3])
    note = psyrat_d_occasion_notice(rel,rt);
else
    note = psyrat_d_occasion_notice(rel,'all');
    if ~isempty(note)
        note = ['The coefficient selection was not recorded. This caution applies only ' ...
            'if occasions are random in the D coefficient. ' note];
    end
end
end

function local_savefig(fh,btn)
%Export the reliability-surface figure to PNG or PDF. exportgraphics captures the
%full figure (every stratum subplot); the export button is hidden during the
%write so it is not included in the saved image, and restored afterward (even on
%error) via onCleanup.
[fn,pth] = uiputfile({'*.png','PNG image (*.png)';'*.pdf','PDF (*.pdf)'},...
    'Save reliability surface figure','dynrel_reliability_surface.png');
if isequal(fn,0); return; end
outfile = fullfile(pth,fn);
%Second review of 0ca2128, finding 2: a figure drawn before a change of the
%installed code or of the result must not publish a label withdrawn since.
%The caption is asked for again immediately before the export and redrawn
%when it changed. Review of f807153, minor 1: when that cannot be done, the
%figure is not exported (one console line says why), so a validated caption
%is never exported after a failed check.
if ~local_recaption(fh)
    fprintf(['Saved no figure: the label of the caption could not be checked ' ...
        'again before the export. Draw the figure again from the viewer, then ' ...
        'save it.\n']);
    return
end
vis = get(btn,'Visible');
set(btn,'Visible','off');
drawnow;
restorebtn = onCleanup(@() set(btn,'Visible',vis));
exportgraphics(fh,outfile,'Resolution',150);
fprintf('Saved reliability surface figure to %s\n',outfile);
end

function tf = local_label_current(L,REL)
%Code review of the solfix2 diff, M1. Whether the label struct L may be
%printed for REL as REL and the installed code are now: the resolver's
%service psyrat_gamma_difftrt_qualification('label_current',L,REL), asked
%once for this figure. Only an explicit true is true; an error is false, so
%the caption keeps the estimand wording (fails closed). The same
%rule as local_gamma_difftrt_label_current in psyrat_startview_dynrel.m.
try
    tf = isequal(psyrat_gamma_difftrt_qualification('label_current',L,REL),true);
catch
    tf = false;
end
end

function caption = local_gdt_caption(summary,obslabel,gdt_rel,gcoeff)
%The Gamma 15/16 caption (second review of 0ca2128, finding 2: built here so
%that the Save figure button can build it again before exporting).
caption = {['Surface: population mean components plus ' obslabel '.'],...
    'Nested shared trials and equal shared occasions; balanced crossed D-study projection.'};
%The label resolved at view time rides on the summary
%(psyrat_dynrel_summary, gamma_difftrt_label); only a validated label
%changes the first line, so when the label table assigns no label
%the two original estimand lines are retained.
if isfield(summary,'gamma_difftrt_label') && isstruct(summary.gamma_difftrt_label)
    try
        gdt_own = 'analysis15';
        if strcmp(summary.gamma_difftrt_target.analysis,'ic_diff_dynrel_sserrvar_trt')
            gdt_own = 'analysis16';
        end
        gdt_entry = summary.gamma_difftrt_label.(gdt_own);
        %(code review of the solfix2 diff, M1; second review of 0ca2128,
        %finding 2) the validated caption only with the result given and
        %while the label may still be printed for it; without the result
        %the caller cannot vouch for the label any more
        if strcmp(gdt_entry.status,'validated_label') && ~isempty(gdt_rel) && ...
                local_label_current(summary.gamma_difftrt_label,gdt_rel)
            %Built on a copy and assigned only when complete (unit 9b,
            %round 2): a malformed label or region notice leaves the
            %estimand caption, never a validated label without
            %its notice.
            newcap = caption;
            newcap{1} = [upper(gdt_entry.label(1)) gdt_entry.label(2:end) ...
                ': population mean components plus ' obslabel '.'];
            %Unit 9b (external review u09, finding 9; a READING for the
            %owner: the specification's "every carrier prints the label and
            %the text line of the label table" includes the figure). A
            %validated label brings the table's text line and the
            %tested-region notice, in the words of
            %psyrat_gamma_difftrt_lines. An unassigned label adds nothing.
            if ischar(gdt_entry.text) && ~isempty(gdt_entry.text)
                newcap{end+1} = gdt_entry.text;
            end
            notes = psyrat_gamma_difftrt_lines('region_notice',gdt_entry);
            newcap = [reshape(newcap,1,[]) notes];
            %Unit 10c round 2 (coordinator's ruling 2a): the general
            %clause, without a count, follows every validated label; the
            %figure shows no table, so it carries no count
            %(psyrat_gamma_difftrt_lines, 'general_clause').
            newcap{end+1} = psyrat_gamma_difftrt_lines('general_clause');
            caption = newcap;
        end
    catch
        %An unreadable label keeps the estimand description.
        return
    end
end
%The scoped recovery finding is historical. It never changes the label
%resolved for an individual fit or for this figure's choice of target.
evidence = psyrat_gamma_difftrt_output_evidence(summary);
if ~isempty(evidence)
    if gcoeff == 2
        caption = [caption {evidence.group_g,evidence.design}];
        if isfield(evidence,'participant_mean_g')
            caption{end+1} = evidence.participant_mean_g;
        end
    else
        %One complete sentence per line keeps the evidence legible on export.
        caption = [caption regexp(evidence.d,'(?<=\.) (?=[A-Z])','split')];
    end
end
end

function ok = local_recaption(fh)
%Second review of 0ca2128, finding 2. Ask for the Gamma 15/16 caption again
%(local_gdt_caption, with the result kept by local_rel_store) and, when it
%differs from the one shown, redraw it: the text, the caption box, and the
%axes shifted by the change in the number of caption lines. Never throws.
%OK (review of f807153, minor 1) is false when the caption could not be
%checked and set: the caller then does not export. On such a failure the
%caption is also set to the estimand lines when they can be made,
%so the figure on screen does not keep a label that was not confirmed. A
%figure without a Gamma 15/16 caption is OK as it is.
ok = true;
cap = [];
devcap = {};
try
    cap = findall(fh,'Tag','psyrat_gamma_difftrt_caption');
    if isempty(cap)
        return
    end
    ok = false;
    if ~isstruct(fh.UserData) || ~isfield(fh.UserData,'dynrel') || ...
            ~isfield(fh.UserData,'summary')
        %(review of 90c977e) a RETURN here leaves the function at once,
        %skipping the fail-closed reset after the try, so the reset is made
        %here: the estimand lines, with the generic surface words
        %(the summary that names the surface is gone)
        set(cap(1),'String',local_gdt_caption(struct(),'observation variance',[],[]));
        return
    end
    meta = fh.UserData.dynrel;
    summary = fh.UserData.summary;
    if strcmp(summary.gamma_difftrt_target.surface_target,'typical_person')
        obslabel = 'typical-person observation variance';
    else
        obslabel = 'population-marginal observation variance';
    end
    devcap = local_gdt_caption(struct(),obslabel,[],[]);   %the estimand lines
    rel = [];
    if isfield(meta,'gdt_rel_id')
        rel = local_rel_store('get',meta.gdt_rel_id);
    end
    %An older Gamma figure can be exported under the current reporting
    %code. Its historical fitted record is not changed by adding the note.
    local_d_figure_note(fh,summary,rel,meta.gcoeff);
    newcap = local_gdt_caption(summary,obslabel,rel,meta.gcoeff);
    if isequal(reshape(cellstr(cap(1).String),[],1),reshape(newcap,[],1))
        ok = true;
        return
    end
    old = 0;
    if isfield(meta,'gdt_caption_extra')
        old = meta.gdt_caption_extra;
    end
    extra = numel(newcap) - 2;
    axs = findobj(fh,'Type','axes');
    for k = 1:numel(axs)
        pos = get(axs(k),'Position');
        set(axs(k),'Position',[pos(1) pos(2)+0.045*(extra - old) pos(3) ...
            max(pos(4)-0.045*(extra - old),0.05)]);
    end
    set(cap(1),'String',newcap,'Position',[0.19 0.015 0.80 0.075+0.0375*extra]);
    fh.UserData.dynrel.gdt_caption_extra = extra;
    ok = true;
catch
    ok = false;
end
if ~ok && ~isempty(cap)
    %fail closed on screen too: the estimand lines (the export is
    %skipped in any case)
    try
        if isempty(devcap)
            devcap = local_gdt_caption(struct(),'observation variance',[],[]);
        end
        set(cap(1),'String',devcap);
    catch
        %nothing more can be done; the export is skipped
    end
end
end

function out = local_rel_store(action,id,rel,fig)
%Second review of 0ca2128, finding 2. The results of the open figures, kept
%in this function's memory (not in the figure, which a saved FIG would carry
%with every draw), by the figure's id, each with the handle of the figure it
%belongs to: 'put' (REL, FIG), 'get' ([] when absent) and 'remove' (the
%deleted figure FIG, from its DeleteFcn). Review of f807153, minor 3: an
%entry is removed only when FIG is the figure it was put for, so closing a
%copy or a reopened FIG, which carry the same id and DeleteFcn, leaves the
%original's entry.
persistent store
if isempty(store)
    store = containers.Map('KeyType','char','ValueType','any');
end
out = [];
switch action
    case 'put'
        store(id) = struct('fig',fig,'rel',rel);
    case 'get'
        if isKey(store,id)
            e = store(id);
            out = e.rel;
        end
    case 'remove'
        if isKey(store,id)
            e = store(id);
            if isequal(e.fig,fig)
                remove(store,id);
            end
        end
end
end
