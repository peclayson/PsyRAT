function psyrat_startview_dynrel(varargin)
%Viewer for dynamic/conditional reliability results (Rast & Clayson, the dynamic
%reliability family, analyses 11-22 and 26-29: non-difference one-facet/two-facet
%at the group or subject level, group-level and subject-level difference scores,
%the concurrent residual-correlation variants, and the person-specific
%NONCONCURRENT difference-of-differences designs). Lets the user choose the
%coefficient (generalizability G(z) or dependability D(z)), the trial count n',
%the credible-interval width, an optional reference cutoff, and (for the
%non-difference variants only) the typical-person vs population-average estimand,
%then view the reliability surface and the variance-component table or export the
%table. The two-facet variants add a reliability-coefficient
%(equivalence/stability/both) and occasion-n' selector.
%For the subject-level variants (the difference analyses 13/16/19/20/21/22, the
%non-difference analyses 26/27, and the DoD analyses 28/29) it also exposes a
%per-participant reliability table (each subject's phi at their own standardized
%dimension value) to view or export.
%
%psyrat_startview_dynrel('psyrat_prefs',psyrat_prefs,'psyrat_data',psyrat_data)
%
%Required Input
% psyrat_data - PsyRAT data structure array (REL.analysis = 'ic_dynrel'
%   or another dynrel-family analysis string)
% psyrat_prefs - PsyRAT preferences structure array
%
%Output
% No variables are returned. Figures/tables are created on demand and can be
%  saved from the viewer.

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

[psyrat_prefs, psyrat_data] = psyrat_findprefsdata(varargin);

if ~isfield(psyrat_prefs,'guis') || ~isfield(psyrat_prefs.guis,'fsize')
    psyrat_prefs.guis.fsize = psyrat_guifsize;
end
fsize = psyrat_prefs.guis.fsize;

REL = psyrat_data.rel;
ndim = REL.ndim;

%the subject-level dynamic difference variants additionally expose a
%per-participant reliability table (each subject's phi at their own z):
%non-concurrent one-facet (13) / two-facet (16), CONCURRENT population-rescor
%one-facet (19) / two-facet (20), and CONCURRENT per-subject-rho one-facet (21) /
%two-facet (22).
issubjtrt = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
issubjrescor = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_rescor');
issubjtrtrescor = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt_rescor');
issubjrho = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_rho');
issubjtrtrho = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt_rho');
%the NON-difference subject-level dynamic variants (one-facet analysis 26 =
%'ic_dynrel_sserrvar', two-facet analysis 27 = 'ic_dynrel_sserrvar_trt') ALSO
%expose a per-participant table (each subject's phi_s(z)); unlike every
%difference subject-level variant they are non-difference, so they also keep the
%estimand selector below (isnondiff).
issubjnondiff = strcmp(REL.analysis,'ic_dynrel_sserrvar');
issubjnondiff_trt = strcmp(REL.analysis,'ic_dynrel_sserrvar_trt');
%the person-specific dynamic NONCONCURRENT difference-of-differences (analyses
%28/29) are subject-level by construction (each participant's own residual SD
%is the estimand), so both expose the per-participant table.
isdod = strcmp(REL.analysis,'ic_dodiff_dynrel_sserrvar');
isdodtrt = strcmp(REL.analysis,'ic_dodiff_dynrel_sserrvar_trt');
isgamma29 = isdodtrt && isfield(REL,'family') && strcmp(REL.family,'gamma') && ...
    isfield(REL,'gammascale') && isequal(REL.gammascale,2);
issubj = strcmp(REL.analysis,'ic_diff_dynrel_sserrvar') || issubjtrt ...
    || issubjrescor || issubjtrtrescor || issubjrho || issubjtrtrho ...
    || issubjnondiff || issubjnondiff_trt || isdod || isdodtrt;

%the trial + occasion two-facet variants (non-difference analysis 14, group-level
%difference analysis 15, subject-level difference analysis 16) additionally expose
%a reliability-coefficient selector (the three test-retest reltypes) and an
%occasion-n' selector (1 occasion by default, or the observed number).
istrt = strcmp(REL.analysis,'ic_dynrel_trt');
isdifftrt = strcmp(REL.analysis,'ic_diff_dynrel_trt');
%the concurrent (rescor) two-facet group-level difference variant (analysis 18)
%also uses the two-facet selectors; the one-facet concurrent variant (analysis 17)
%does not. The two-facet subject-level concurrent variants (population-rescor
%analysis 20, per-subject-rho analysis 22) also use the selectors.
isdifftrtrescor = strcmp(REL.analysis,'ic_diff_dynrel_trt_rescor');
istwofacet = istrt || isdifftrt || issubjtrt || isdifftrtrescor ...
    || issubjtrtrescor || issubjtrtrho || issubjnondiff_trt ...
    || isdodtrt; %two-facet variants use the selectors

%the estimand selector (hmarg: typical person vs population average) averages
%over the person-scale random effect and is meaningful only for the NON-difference
%variants (one-facet analysis 11 = 'ic_dynrel', trial+occasion analysis 14 =
%'ic_dynrel_trt'). Every difference variant computes ONE surface (the
%typical-person reference under the Gaussian family; a population average under
%the gamma family, named in the export header), so the selector is disabled
%there to avoid implying a choice that is not offered.
isnondiff = strcmp(REL.analysis,'ic_dynrel') || strcmp(REL.analysis,'ic_dynrel_trt') ...
    || issubjnondiff || issubjnondiff_trt;
%under the GAMMA family the same control selects the explicit Q9 SURFACE
%target instead (population-marginal primary, default; typical-person
%companion), passed to the summary as 'surface_target'. The Gaussian
%'marginal' Boolean is never sent for a gamma run: it selected nothing there
%(GUI-1) and its historical value 0 meant the population surface.
isgammanondiff = isnondiff && isfield(REL,'family') && strcmp(REL.family,'gamma');
isgammanewdiff = isfield(REL,'family') && strcmp(REL.family,'gamma') && ...
    isfield(REL,'gammascale') && isequal(REL.gammascale,2) && ...
    any(strcmp(REL.analysis,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
pairedNote='';
if isfield(REL,'family') && strcmp(REL.family,'gamma') && isfield(REL.out,'rho_e')
    if strcmp(REL.analysis,'ic_diff_dynrel_rescor')
        pairedNote='Experimental Gamma 17. Match trial positions. Raw variance and covariance intervals only. Residual SD mean unavailable.';
    elseif strcmp(REL.analysis,'ic_diff_dynrel_trt_rescor')
        pairedNote='Development-only Gamma 18. Match trial positions across visits. Unverified raw means appear as NaN. Check each fit.';
    end
end
%Gamma analysis 21 (participant-specific residual correlation) carries its
%result in REL.out.ssrho. Its participant table is scored at the length the
%feasibility study evaluated (24 trial pairs) unless another is asked for, so
%the "Trials n'" field below says so and also accepts the word observed
%(psyrat_gamma_ssrho_summary).
isssrho = isfield(REL,'out') && isstruct(REL.out) && isfield(REL.out,'ssrho');

%Gamma analysis 20 is not to be reported (G181). The text is that of the export
%header; it takes the place and the size of the other notes.
gamma20Note = psyrat_gamma20_notice(REL);

%RESTRICTED design-maturity note (queue row 3a, owner rulings 2-4 of
%2026-09-21): the gamma two-facet designs 14 and 27, location-scale and log-nu
%alike, say on screen that their variance components and pooled residual are
%not recovered with few occasions. Family AND exact
%label, never gammascale (stamped on every run). Analysis 25 has its own note
%in psyrat_startview_trt; the one-facet gamma designs (11, 26) are outside the
%label (ruling 4). The words come from psyrat_gamma_twofacet_restriction, the
%same source as the export header and the Analyze-time notice.
isrestricted = (istrt || issubjnondiff_trt) && isfield(REL,'family') ...
    && strcmp(REL.family,'gamma');

%Few-occasion line for Gamma 15/16 (adopted instruction of 2026-11-18, decision
%6): the prior sensitivity must be visible on screen, not only in an export. The
%count is the FITTED occasion count (REL.out.nocc), not the "Occasions n'"
%D-study setting below, and the text says so. The count logic, the stratum
%names and the wording come from psyrat_gamma_difftrt_fewocc, the source of the
%export-header notice. A stratum below five gives the concise notice; an
%unreadable or missing count gives the unavailable disclosure (never read as
%"five or more"); five or more everywhere gives no line and no extra space.
fewocc_str = '';
outputEvidence = [];
dNotice = psyrat_d_occasion_notice(REL,3);
if isgammanewdiff
    fewocc = psyrat_gamma_difftrt_fewocc(REL);
    fewocc_str = fewocc.viewer;
    outputEvidence = psyrat_gamma_difftrt_output_evidence(REL);
end

%Unit 10b, Gamma 15/16 only: the fit qualification on screen (whether the
%sampler and precision gate passed at fit time, which criteria failed, the
%refit history), read from the records stored with the result by
%psyrat_gamma_difftrt_finalize. The gate is never evaluated here. The words
%come from psyrat_gamma_difftrt_gate_lines; [] is the selection the viewer
%opens at (the default one), and buildSummary refreshes the line for the
%selection a summary displays. A legacy result says "assessment unavailable",
%never "passed".
qual_str = '';
gdt_check = [];
gdt_gi = [];
%Unit 10c (integ-det-a, item 5): true while the qualification line of the
%displayed selection says that its display failed. psyrat_gamma_difftrt_gate_
%lines, which never throws by its contract, is then broken (a path double,
%a damaged install), and gdtMarks, which calls the same function for the same
%selection, fails too: ONE failure gets ONE console line, the qualification
%line's, which says that the marks are not shown either.
gdtQualFailed = false;
if isgammanewdiff
    try
        %Unit 9b, round 2: the digest of the gate's inputs (with the values of
        %the per-draw fields, ESTIMATED 0.3 to 5 s for a large analysis-16
        %result) is computed ONCE for this window, for its stored-record
        %checks: the result cannot change while it is displayed. The label
        %form of the resolver ignores it and computes the record from REL
        %itself (second review of 999267d, finding 3).
        gdt_gi = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
        gdt_check = psyrat_gamma_difftrt_qualification('stored_record_check',REL, ...
            local_gamma_difftrt_gi_opts(gdt_gi,struct()));
        gdt_qual = psyrat_gamma_difftrt_gate_lines(REL,[],gdt_check);
        qual_str = gdt_qual.viewer;
        %Round 2: the stored-record check (unit 9's resolver, which hashes
        %the summary code once) is kept for this window, so that later
        %refreshes reuse it instead of hashing again.
        gdt_check = gdt_qual.record_check;
    catch err
        %a display defect must not stop the viewer from opening; it is
        %never silent: the line says so, with the identifier, and so does
        %one console line (round 3)
        qual_str = local_gamma_difftrt_qual_failed(err);
        gdtQualFailed = true;
    end
end

%close the setup gui if open
psyrat_gui = findobj('Tag','psyrat_gui');
if ~isempty(psyrat_gui)
    close(psyrat_gui);
end

figwidth = 560;
rowspace = 35;
figheight = 470;
if issubj
    figheight = figheight + rowspace*1.1; %room for the per-participant buttons
end
if istwofacet
    figheight = figheight + rowspace*2; %room for the reltype + occasion-n' rows
end
if isrestricted || isgammanewdiff || ~isempty([pairedNote gamma20Note])
    figheight = figheight + rowspace*1.6; %room for the three-line RESTRICTED note
end
figy = 400; %bottom edge of the window on screen
evidenceSpace = 0;
if ~isempty(outputEvidence)
    evidenceSpace = rowspace*2;
    figheight = figheight + evidenceSpace;
    figy = figy - evidenceSpace;
end
if ~isempty(fewocc_str)
    figheight = figheight + rowspace*2.5; %room for the few-occasion line (up to 5 lines)
    %grow DOWN, not up: the top edge stays where it was without the line
    %(at most 400 + 690.5 px for analysis 16, inside a 1117-px display), so
    %the extra band cannot push the title bar off a laptop screen
    figy = figy - rowspace*2.5;
end
if isgammanewdiff
    %Unit 10b: room for the fit-qualification line (1.8 rows) and the row of
    %the "Prior sensitivity" and "Qualification details" buttons (1.1 rows).
    %The window grows DOWN by the same amount, as for the few-occasion line,
    %so its top edge stays where it was.
    figheight = figheight + rowspace*2.9;
    figy = figy - rowspace*2.9;
end
figheight = figheight + rowspace*1.1; %room for the row of the Done button (G203)
figy = figy - rowspace*1.1;
figheight = figheight + rowspace*1.6; %room for the navigation row (B18; 50-px buttons, sibling height)
row = figheight - rowspace*1.6;
lcol = 30;
rcol = (figwidth/9)*5; %560-px base: the two-facet widening below keeps the right column in place
if istwofacet; figwidth = 660; end %G106: room for the two-facet reliability selectors
psyrat_gui = psyrat_newfigure('unit','pix',...
    'position',[400 figy figwidth figheight],...
    'menub','no','name','Dynamic Reliability: View Results',...
    'numbertitle','off','resize','off');

%TAG REQUIRED (B48): psyrat_start's teardown matches on a 'psyrat_' Tag
%prefix, so an untagged viewer would survive it. The Tag is DELIBERATELY NOT
%'psyrat_gui' -- that name means the setup screen, which this function looks
%up and closes above, and reusing it would make that lookup ambiguous.
psyrat_gui.Tag = 'psyrat_gui_dynrelview';

uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','center',...
    'String',['Dataset:  ' REL.filename],...
    'Position',[0 row figwidth 25]);
row = row - rowspace*.8;

dimstr = strjoin(cellfun(@(x) char(string(x)),REL.dim_names,...
    'UniformOutput',false),', ');
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','center',...
    'String',sprintf('Dimensions (standardized): %s',dimstr),...
    'Position',[0 row figwidth 25]);
row = row - rowspace;

%the on-screen RESTRICTED note (see isrestricted above): 50 px tall in the
%1.6-row space reserved for it, sized from a render at the old 560-px width
%(three lines, 2026-09-21); its wrap in the 660-px two-facet window (G106)
%must be read from a render, not assumed; tagged for the headless viewer test
if isrestricted || isgammanewdiff || ~isempty([pairedNote gamma20Note])
    notetag = 'psyrat_dynrel_restriction_note';
    if ~isempty(gamma20Note)
        R.screen = gamma20Note;
        notetag = 'psyrat_dynrel_gamma20_note';
    elseif ~isempty(pairedNote)
        R.screen=pairedNote;
    elseif isgammanewdiff
        R.screen = ['Gamma dynamic two-facet difference. Review the recovery evidence ' ...
            'for each coefficient and the diagnostics for this fit.'];
        %Unit 9: the note claims nothing more until a summary is displayed;
        %buildSummary then shows the label resolved at THAT summary's
        %selection (summ.gamma_difftrt_label). This line is what the note
        %says without a validated label.
        gdt_note_default = R.screen;
    else
        R = psyrat_gamma_twofacet_restriction();
    end
    uicontrol(psyrat_gui,'Style','text','fontsize',max(fsize-1,8),...
        'HorizontalAlignment','center',...
        'Tag',notetag,...
        'String',R.screen,...
        'Position',[lcol row-25 figwidth-2*lcol 50]);
    row = row - rowspace*1.6;
end

%the few-occasion line (see fewocc_str above), directly under the short
%caution it adds to. An 80-px box in a 2.5-row (87.5-px) band: 7 px clear of the
%caution's bottom edge, 3.5 px clear of the Coefficient row's 28-px popup.
%The 80 px are an estimate, not a measurement: the texts run 330 to 390
%characters, about three lines at fsize-1 = 10 pt and four to five at 12 pt in
%the 600-px box, at about 16 px a line. The
%wrap (and any clipping with long stratum labels or several strata) must be
%read from a render in the click-through. The tooltip repeats the whole text,
%so it stays readable even if the box clips.
if ~isempty(fewocc_str)
    uicontrol(psyrat_gui,'Style','text','fontsize',max(fsize-1,8),...
        'HorizontalAlignment','center',...
        'Tag','psyrat_dynrel_fewocc_note',...
        'String',fewocc_str,...
        'Tooltip',fewocc_str,...
        'Position',[lcol row-56 figwidth-2*lcol 80]);
    row = row - rowspace*2.5;
end

%Unit 10b: the fit-qualification line (see qual_str above), under the
%caution or the few-occasion line. A 52-px box in a 1.8-row (63-px) band: its
%top edge is at least 1 px below the box above it, and its bottom edge 13 px
%above the Coefficient row's 28-px popup. About three lines at fsize-1; the
%wrap must be read in the click-through, and the tooltip repeats the text.
if isgammanewdiff
    uicontrol(psyrat_gui,'Style','text','fontsize',max(fsize-1,8),...
        'HorizontalAlignment','center',...
        'Tag','psyrat_dynrel_qualification_note',...
        'String',qual_str,...
        'Tooltip',qual_str,...
        'Position',[lcol row-22 figwidth-2*lcol 52]);
    row = row - rowspace*1.8;
end

%coefficient (G vs D)
evidenceControl = [];
if ~isempty(outputEvidence) || ~isempty(dNotice) || isgamma29
    controlsAboveEvidence = findall(psyrat_gui,'Type','uicontrol');
    evidenceControl = uicontrol(psyrat_gui,'Style','text','FontSize',max(fsize-1,8), ...
        'HorizontalAlignment','left','Tag','psyrat_gamma_difftrt_output_evidence', ...
        'Position',[lcol row+31-evidenceSpace figwidth-2*lcol max(1,evidenceSpace-10)]);
    row = row - evidenceSpace;
end
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left','String','Coefficient:',...
    'Position',[lcol row 220 25]);
hcoeff = uicontrol(psyrat_gui,'Style','pop','fontsize',fsize,...
    'String',{'Generalizability G(z)','Dependability D(z)'},'Value',1,...
    'Position',[rcol row 200 28],'Callback',@updateOutputEvidence);
row = row - rowspace;

%trial count n'
obsLabel = 'Trials n'' (blank = per-group median):';
obsTip = '';
if isgamma29
    obsLabel = 'Trials (blank = cell medians)';
    obsTip = ['Blank uses each cell''s rounded median by stratum. A number sets ' ...
        'the same trial count in all four cells for the surface and standardized scores.'];
end
if isssrho
    %Gamma analysis 21: a blank field is the evaluated length, not a median
    %of the observed counts, and the word observed asks for each
    %participant's own count. Both texts take the length from the frozen
    %policy, the source the summary uses.
    P21 = psyrat_gamma_ssrho_policy();
    nEval = P21.evaluated.score_pairs;
    obsLabel = sprintf('Trials n'' (blank = %d, or observed):',nEval);
    obsTip = sprintf(['Score length of the participant table, in trial pairs. Blank: %d '...
        'trial pairs, the length the feasibility study evaluated. Type observed for each '...
        'participant''s own number of observed pairs, or a positive number for that length, '...
        'rounded to a whole number of pairs (at least 1). Any other entry is cleared and '...
        'scored as blank.'],nEval);
end
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String',obsLabel,'Tooltip',obsTip,...
    'Position',[lcol row 320 25]);
hobs = uicontrol(psyrat_gui,'Style','edit','fontsize',fsize,...
    'String','','Tooltip',obsTip,'Position',[rcol row 200 28]);
row = row - rowspace;

%credible interval
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left','String','Credible interval (0-1):',...
    'Position',[lcol row 220 25]);
hci = uicontrol(psyrat_gui,'Style','edit','fontsize',fsize,...
    'String','0.95','Position',[rcol row 200 28]);
row = row - rowspace;

%reference cutoff
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left','String','Reference cutoff (blank = none):',...
    'Position',[lcol row 300 25]);
hcut = uicontrol(psyrat_gui,'Style','edit','fontsize',fsize,...
    'String','','Position',[rcol row 200 28]);
row = row - rowspace;

%estimand: typical person vs population average (disabled for difference
%variants, where only the typical-person reference surface is computed).
%Under gamma the two choices are the Q9 surface targets, primary first.
if isnondiff || isgammanewdiff; marg_enable = 'on'; else; marg_enable = 'off'; end
marg_value = 1;
if isgammanondiff || isgammanewdiff
    marg_strings = {'Population-marginal surface (primary)',...
        'Typical-person surface (zero person effects)'};
    if isgammanewdiff
        marg_strings = {'Population-marginal observation variance',...
            'Typical-person observation variance'};
    end
    %reopen to the SAVED explicit choice: the same resolver the summary uses
    %(explicit option > valid stored stamp > historical primary) decides the
    %initial selection, so a stored typical_person reopens as choice 2 while
    %an unstamped legacy result and a fresh fit (stamped primary) open as 1.
    %A malformed/incoherent stamp is left at choice 1 here; the summary
    %raises the precise refusal when a button is pressed.
    try
        if isgammanewdiff
            stored_target = psyrat_gamma_difftrt_target(REL);
        else
            stored_target = psyrat_gamma_target_resolve(REL,[],[],[]);
        end
        if strcmp(stored_target,'typical_person')
            marg_value = 2;
        end
    catch
        marg_value = 1;
    end
elseif ~isempty(pairedNote)
    marg_strings = {'Population average at the selected moderator'};
elseif isssrho
    marg_strings = {'No surface: values per participant'};
elseif isfield(REL,'family') && strcmp(REL.family,'gamma') && ~contains(REL.analysis,'dodiff')
    marg_strings = {'Population average'};   %the gray control named the Gaussian default (G197)
elseif any(strcmp(REL.analysis,{'ic_diff_dynrel','ic_diff_dynrel_rescor', ...
        'ic_diff_dynrel_trt','ic_diff_dynrel_trt_rescor'}))
    marg_strings = {'One residual SD per event, all participants'};   %NUM-209
else
    marg_strings = {'Typical person (delta_p = 0)','Population average (lognormal)'};
end
%G125 native D: the closed popup cut "Population-marginal surface (primary)"
%at 230 px. It now reaches LEFT from the same right edge (rcol + 230), wide
%enough for the longest option by the estimate in TestG125GuiLayout at fsize
%11 and 13, and the label box is narrowed to stay clear of it. Strings, order,
%Value and Enable are unchanged.
marg_w = 400;
marg_x = rcol + 230 - marg_w;
uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','left','String','Estimand:','Enable',marg_enable,...
    'Position',[lcol row 100 25]);
hmarg = uicontrol(psyrat_gui,'Style','pop','fontsize',fsize,...
    'String',marg_strings,'Tag','psyrat_dynrel_estimand',...
    'Value',marg_value,'Enable',marg_enable,'Position',[marg_x row marg_w 28]);

%trial + occasion two-facet: coefficient reltype + occasion n' selectors. The
%popup Value (1/2/3) maps directly to the psyrat_rel_trt reltype; the default is
%3 (both facets random), the brms-notes dynamic coefficient.
hreltype = [];
hnocc = [];
if istwofacet
    row = row - rowspace;
    uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
        'HorizontalAlignment','left','String','Reliability coefficient:',...
        'Position',[lcol row 220 25]);
    %Native F: the 300-px default clips at fsize 13. Grow left,
    %keeping the right edge and the 220-px row label clear.
    hreltype = uicontrol(psyrat_gui,'Style','pop','fontsize',fsize,...
        'String',{'Equivalence (occasion fixed)',...
        'Stability (trial fixed)',...
        'Equivalence + stability (both random)'},'Value',3,...
        'Position',[rcol-50 row 350 28],'Callback',@updateOutputEvidence);
    row = row - rowspace;
    uicontrol(psyrat_gui,'Style','text','fontsize',fsize,...
        'HorizontalAlignment','left','String','Occasions n'':',...
        'Position',[lcol row 220 25]);
    hnocc = uicontrol(psyrat_gui,'Style','pop','fontsize',fsize,...
        'String',{'1 occasion','Observed occasions'},'Value',1,...
        'Position',[rcol row 230 28]);
    if isgamma29
        set(hnocc,'String',{'1 occasion','Observed cell medians'}, ...
            'Tooltip','Use one visit or the rounded median visits per cell in each stratum.');
    end
end
updateOutputEvidence();
row = row - rowspace*1.4;

%buttons
bw = (figwidth - 2*lcol - 20)/2;
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String','Plot reliability surface',...
    'Position',[lcol row bw 32],'Callback',@plotSurface);
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String','Show variance components',...
    'Position',[lcol+bw+20 row bw 32],'Callback',@showVarcomp);
row = row - rowspace*1.1;
if ~isssrho
    %the numbers of the plot (G203); gamma analysis 21 has no surface
    uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
        'String','Save reliability surface table (CSV)',...
        'Position',[lcol row bw 32],'Callback',@saveSurface);
end
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String','Save variance table (CSV)',...
    'Position',[lcol+bw+20 row bw 32],'Callback',@saveVarcomp);

%subject-level variant: per-participant reliability table view/export
if issubj
    row = row - rowspace*1.1;
    uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
        'String','Show per-participant table',...
        'Position',[lcol row bw 32],'Callback',@showSubjTable);
    uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
        'String','Save per-participant table (CSV)',...
        'Position',[lcol+bw+20 row bw 32],'Callback',@saveSubjTable);
end

%Unit 10b, Gamma 15/16 only: the prior-sensitivity table on screen (R1) and
%the fit-qualification details (R4). Neither button refits, computes a
%sensitivity record or evaluates the gate: both read what the result stores.
if isgammanewdiff
    row = row - rowspace*1.1;
    uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
        'String','Prior sensitivity',...
        'Tooltip','Show the stored prior-sensitivity rows for the current selection',...
        'Position',[lcol row bw 32],'Callback',@showSensitivity);
    uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
        'String','Qualification details',...
        'Tooltip','Show the stored sampler and precision gate record and the refit history',...
        'Position',[lcol+bw+20 row bw 32],'Callback',@showQualification);
end

%navigation row (B18): every sibling viewer carries these two buttons; the
%setup GUI is already closed on entry, so without them Done strands the user
%at a bare prompt with no way back or to another stored result. Same
%local-callback idiom as psyrat_startview_sing/_trt. The two-line label needs
%the siblings' 50-px button height (btn_height = 50 in sing/trt/dodiff); 32
%clips its second line, so the row step and figheight reservation are 1.6.
row = row - rowspace*1.1;
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String','Done',...
    'Position',[lcol row 2*bw+20 32],'Callback',@(~,~) close(psyrat_gui));
row = row - rowspace*1.6;
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String','Back to Home',...
    'Position',[lcol row bw 50],'Callback',{@psyrat_svb,psyrat_gui});
uicontrol(psyrat_gui,'Style','push','fontsize',fsize,...
    'String',{'Open Another';'.psyrat File'},...
    'Position',[lcol+bw+20 row bw 50],...
    'Tooltip','Open a different processed PsyRAT (.psyrat) file',...
    'Callback',{@psyrat_view_loadnewfile,psyrat_gui});

% ---- nested callbacks (share REL/fsize) -----------------------------------

%cache the computed surface so repeated clicks (plot / show table / save) do not
%recompute the full per-stratum posterior surface; recompute only when the
%CI / n' / estimand inputs change.
cachedSumm = [];
cachedKey = '';
%Unit 10b (Gamma 15/16 only): the selection of the last summary built (its
%CI, n' requests, surface target and coefficient kind), its cache key, and a
%cache of the prior-sensitivity rows per selection and stratum, so that
%switching strata in the sensitivity window does not read a record twice.
%gdtSel stays [] (the default selection) until a summary is built.
gdtSel = [];
gdtKey = 'default';
%Unit 9b (external review u09, findings 4 and 8). cachedBaseLabel: the label
%the summary resolved WITHOUT the gate, kept apart from
%cachedSumm.gamma_difftrt_label (which may hold a label evaluated on
%request). gdtEval: a gate evaluated on the user's request in the
%qualification details, for the selection key gdtEval.key ([] when none).
cachedBaseLabel = [];
gdtEval = [];
gdtSensKeys = {};
gdtSensVals = {};
%Code review of the solfix2 diff, note (b): the prior-sensitivity windows this
%viewer opened, so that an on-request verdict applied later can rebuild the
%rows of a window that shows the same selection (setGdtEval).
gdtSensFigs = gobjects(0);

    function summ = buildSummary()
        %A bad entry is replaced in its field, so that the window shows what was
        %used (G227, G230). A bad count is cleared: blank means the default count,
        %and a number written there would be a projection at the next click.
        ciperc = local_parse_pos(get(hci,'String'),NaN);
        if ~(ciperc < 1)
            ciperc = 0.95;
            set(hci,'String','0.95');
            fprintf('PsyRAT: the interval width must lie between 0 and 1; 0.95 is used.\n');
        end
        obsstr = strtrim(get(hobs,'String'));
        if isempty(obsstr)
            obs = [];
        elseif isssrho && strcmpi(obsstr,'observed')
            %Gamma analysis 21: each participant's own number of observed pairs
            obs = 'observed';
        else
            obs = local_parse_pos(obsstr,[]);
            if ~isempty(pairedNote) && (isempty(obs) || obs~=fix(obs) || ...
                    isempty(regexp(obsstr,'^[0-9]+$','once')) || obs>=flintmax)
                error('psyrat:pairedProjection','Enter one positive whole number of matched pairs or leave the field blank.');
            end
            if isssrho && isempty(obs)
                %Gamma analysis 21: text that is neither observed nor a
                %positive number (a misspelled observed, 0, -10) is scored
                %at the default, so the field is cleared to show the length
                %that is used; the notes and export headers name it
                set(hobs,'String','');
            elseif isempty(obs)
                set(hobs,'String','');
                fprintf('PsyRAT: the trial count must be a positive number; the default count is used.\n');
            end
        end
        %the estimand control: the Gaussian marginal Boolean, or under gamma the
        %explicit surface target (never both; a gamma run always sends
        %marginal = 0, its historical value, plus 'surface_target')
        targetArg = {};
        tgtKey = '';
        if isgammanondiff || isgammanewdiff
            targets = {'population_marginal','typical_person'};
            surface_target = targets{get(hmarg,'Value')};
            marginal = 0;
            targetArg = {'surface_target',surface_target};
            tgtKey = ['|tgt' surface_target];
        else
            marginal = get(hmarg,'Value') - 1; %1->0 typical, 2->1 marginal
        end

        %trial + occasion two-facet selectors (reltype + occasion n'); inert for
        %the other dynrel analyses (handles are empty there).
        extra = {};
        relKey = '';
        if istwofacet
            reltype = get(hreltype,'Value');     %1/2/3 -> psyrat_rel_trt reltype
            if get(hnocc,'Value') == 2
                noccArg = 'observed';
            else
                noccArg = [];                    %default: 1 occasion
            end
            extra = {'reltype',reltype,'nocc',noccArg};
            if isempty(noccArg); noccLbl = '1'; else; noccLbl = noccArg; end
            relKey = sprintf('|rt%d|nocc%s',reltype,noccLbl);
        end

        %num2str at DEFAULT precision keeps only about six significant digits,
        %so two different requests could share a key while the summary resolved
        %them to different counts: it prints 20.499999 and 20.5 both as '20.5',
        %but max(1,round(obs)) turns those into n' = 20 vs 21. The second save
        %then reused the first surface, and the plot, table and export header
        %all reported the stale n'. 17 digits round-trips any double, so
        %distinct requests now get distinct keys.
        if isempty(obs); obsKey = 'auto'; elseif ischar(obs); obsKey = obs; else; obsKey = num2str(obs,17); end
        %the surface target is part of the key (Q9): switching A -> B -> A
        %must return A's surface, never B's cached one
        %Gamma 15/16 (unit 10b, external review finding 4): the interval
        %width enters the key at 17 significant digits, which round-trips any
        %double, so 0.95 and 0.9500004 are two selections for the summary
        %cache and the prior-sensitivity cache alike. Every other design keeps
        %the six-decimal key it had.
        ciKey = sprintf('%.6f',ciperc);
        if isgammanewdiff || isgamma29
            ciKey = num2str(ciperc,17);
        end
        key = sprintf('%s|%s|%d%s%s',ciKey,obsKey,marginal,relKey,tgtKey);
        %Unit 10b: record the displayed selection for the sensitivity and
        %qualification displays, and say on screen whether the stored gate
        %verdict applies to it (Gamma 15/16 only; cheap: no gate is run).
        if isgammanewdiff
            gdtSel = struct('CI',ciperc,'obs',{obs},'nocc',{noccArg}, ...
                'surface_target',surface_target,'reltype',reltype);
            gdtKey = key;
            %Unit 9b (finding 8): the label and the stored-record check are
            %asked again on every display, and a cached summary is used only
            %while both are what they were when it was built (a change of the
            %installed code, the path or the label table in this session
            %rebuilds it, and drops a gate evaluated on request). Only what
            %can change in a session is asked again (the installed code, the
            %path, the label table); the gate-input digest of this window
            %(gdt_gi) is reused by the stored-record check only. COST PER
            %CLICK: one 'stored_record_check' (the summary side hashed, about
            %0.1 s measured in the unit-9 runs, plus the fit and draw checks
            %on stored fields), and one resolver call (a function call while
            %the label table has empty entries; once it names a label,
            %one more summary-side hash, plus one gate-input digest, which the
            %resolver computes itself, only when it reuses a stored verdict
            %or the label is validated: second review of 999267d, finding 3,
            %and code review of the solfix2 diff, m7). A carrier that prints
            %a validated label asks 'label_current' once more (gdtCurrentSumm,
            %local_gamma_difftrt_set_note).
            [gdt_fresh,gdt_check] = local_gamma_difftrt_fresh(REL,cachedBaseLabel,gdt_check,gdt_gi);
            %(third review of a4cf4c9, finding 4) the key of an evaluation
            %discarded here, so that its open sensitivity windows are
            %rebuilt from the new state below
            dropped = '';
            if ~isempty(gdtEval)
                dropped = gdtEval.key;
            end
            if ~gdt_fresh
                cachedKey = '';
                %(code review of the solfix2 diff, m1) the evaluation is
                %dropped, and with it every cached sensitivity row: rows
                %built under the earlier stored-record check or the earlier
                %evaluation are never served again
                setGdtEval([]);
            elseif ~isempty(gdtEval) && ~strcmp(local_check_digest(gdt_check), ...
                    gdtEval.summary_digest)
                %(review of f807153, minor 6) an evaluation made under other
                %installed summary code is discarded, whatever its label;
                %the digest is the one the freshness check just obtained
                setGdtEval([]);
            else
                dropped = '';
            end
            gdtQualFailed = ~local_gamma_difftrt_set_qual(psyrat_gui,REL,gdtSel,gdt_check);
            if ~isempty(dropped)
                refreshSensWindows(dropped);
            end
        end
        if strcmp(key,cachedKey) && ~isempty(cachedSumm)
            summ = cachedSumm;
            applyGateEvaluation();
            return;
        end

        summ = psyrat_dynrel_summary(REL,'CI',ciperc,'obs',obs,...
            'marginal',marginal,extra{:},targetArg{:});
        %record the n' REQUEST alongside the resolved per-stratum counts so
        %the export header can label their source: [] = blank field (each
        %stratum's median default), a scalar = user override. Viewer-local
        %annotation; the summary contract stores only the RESOLVED counts.
        summ.obs_request = obs;
        %likewise the selected test-retest coefficient (G187); the figure, the
        %participant note and the file headers print it
        summ.coefficient = '';
        if istwofacet && ~isgamma29
            kinds = {'equivalence (occasion fixed)','stability (trial fixed)', ...
                'equivalence and stability (both random)'};
            summ.coefficient = kinds{reltype};
        end
        cachedSumm = summ;
        cachedKey = key;
        %Unit 9: the on-screen note says what THIS summary may claim, the
        %label resolved at the summary's own selection; only a validated
        %label replaces the standard estimand note.
        if isgammanewdiff
            cachedBaseLabel = [];
            if isfield(summ,'gamma_difftrt_label')
                cachedBaseLabel = summ.gamma_difftrt_label;
            end
            local_gamma_difftrt_set_note(psyrat_gui,summ,REL,gdt_note_default);
            applyGateEvaluation();
            summ = cachedSumm;
        end
    end

    function applyGateEvaluation()
        %Unit 9b (finding 4): a gate evaluated on request for THIS selection
        %replaces the summary's label on the cached summary, the note and the
        %qualification line; any other selection keeps the summary's own.
        %Second review of 999267d, finding 5: the cached summary must also be
        %the one built for that key (a rebuild that failed leaves the
        %previous selection's summary cached while gdtKey already names the
        %new one), so the verdict is never written onto another selection.
        if isempty(gdtEval) || ~strcmp(gdtEval.key,gdtKey) || isempty(cachedSumm) || ...
                ~strcmp(cachedKey,gdtEval.key)
            return
        end
        cachedSumm.gamma_difftrt_label = gdtEval.L;
        local_gamma_difftrt_set_note(psyrat_gui,cachedSumm,REL,gdt_note_default);
        qn = findobj(psyrat_gui,'Tag','psyrat_dynrel_qualification_note');
        if ~isempty(qn)
            set(qn,'String',gdtEval.line,'Tooltip',gdtEval.line);
        end
    end

    function plotSurface(~,~)
        summ = buildSummary();
        gcoeff = 3 - get(hcoeff,'Value'); %1->G(2), 2->D(1)
        cutoff = local_parse_pos(get(hcut,'String'),[]);
        if ~isempty(cutoff) && cutoff > 1, cutoff = []; end
        if isempty(cutoff) && ~isempty(strtrim(get(hcut,'String')))
            set(hcut,'String','');   %the plot has no cutoff line
            fprintf('PsyRAT: the reference cutoff must lie between 0 and 1; no cutoff is drawn.\n');
        end
        %(code review of the solfix2 diff, M1) REL lets the figure ask the
        %resolver whether the summary's label may still be printed
        %('label_current'), once for this figure
        psyrat_dynrelplot(summ,'gcoeff',gcoeff,'cutoff',cutoff,'rel',REL);
    end

    function updateOutputEvidence(varargin)
        if isempty(evidenceControl), return; end
        words = {};
        if hcoeff.Value == 1
            if ~isempty(outputEvidence)
                words = {outputEvidence.group_g};
            end
        else
            if ~isempty(hreltype)
                notice = psyrat_d_occasion_notice(REL,hreltype.Value);
                if ~isempty(notice); words{end+1} = notice; end
            end
            if ~isempty(outputEvidence)
                words{end+1} = outputEvidence.d;
            end
        end
        if isgamma29
            words{end+1} = ['Gamma 29 withholds G/D means for unequal trial or visit counts. ' ...
                'Response-scale component and SEM means lack finite expectations. ' ...
                'Inspect the intervals and validity flags.'];
        end
        str = strjoin(words,' ');
        set(evidenceControl,'String',str,'Tooltip',str);
        %Use the actual font and wrapped text. No space is reserved for a
        %one-sided D caution while the user views G or fixed-occasion D.
        space = 0;
        if ~isempty(str)
            [~,box] = textwrap(evidenceControl,{str});
            space = ceil(1.25*box(4)) + 14;
        end
        change = space - evidenceSpace;
        if change ~= 0
            win = psyrat_gui.Position;
            psyrat_gui.Position = win + [0 -change 0 change];
            for ctl = reshape(controlsAboveEvidence,1,[])
                ctl.Position = ctl.Position + [0 change 0 0];
            end
            box = evidenceControl.Position;
            box(4) = max(1,space-10);
            evidenceControl.Position = box;
            evidenceSpace = space;
        end
        if isempty(str); evidenceControl.Visible = 'off'; else; evidenceControl.Visible = 'on'; end
    end

    function refreshSensWindows(key)
        %The open prior-sensitivity windows of selection KEY rebuild their
        %rows (code review of the solfix2 diff, note (b); review of
        %f807153, minor 4: also when an evaluation is withdrawn).
        for k = 1:numel(gdtSensFigs)
            try
                sf = gdtSensFigs(k);
                if isvalid(sf)
                    Us = get(sf,'UserData');
                    if isstruct(Us) && isfield(Us,'key') && strcmp(Us.key,key)
                        refreshSensitivity(sf);
                    end
                end
            catch
                %a window that cannot be refreshed keeps its rows; its
                %export is rebuilt from the cache in any case
            end
        end
        gdtSensFigs = gdtSensFigs(isvalid(gdtSensFigs));
    end

    function tf = gdtEvalCurrent(key)
        %Review of f807153, minors 5 and 6. Whether the evaluation in force
        %for KEY may still be shown: it was made under the installed summary
        %code (the digest of a stored-record check made now, which also
        %refreshes gdt_check; one summary-side hash), and its label may
        %still be printed ('label_current'; asked only for a validated
        %label). False on any failure.
        tf = false;
        try
            if isempty(gdtEval) || ~strcmp(gdtEval.key,key)
                return
            end
            gdt_check = psyrat_gamma_difftrt_qualification('stored_record_check',REL, ...
                local_gamma_difftrt_gi_opts(gdt_gi,struct()));
            if ~strcmp(local_check_digest(gdt_check),gdtEval.summary_digest)
                return
            end
            tf = local_gamma_difftrt_label_current(gdtEval.L,REL);
        catch
            tf = false;
        end
    end

    function withdrawEvaluation(key0,sel0)
        %Second review of 0ca2128, finding 3, and review of f807153, minors
        %4 and 5: the evaluation is cleared, the displayed summary of KEY0
        %gets back the label it resolved without the gate, the main window's
        %note and line are set from it and from the stored records, and the
        %open sensitivity windows of KEY0 rebuild their rows.
        setGdtEval([]);
        if strcmp(cachedKey,key0) && ~isempty(cachedSumm)
            cachedSumm.gamma_difftrt_label = cachedBaseLabel;
            local_gamma_difftrt_set_note(psyrat_gui,cachedSumm,REL,gdt_note_default);
        end
        if strcmp(gdtKey,key0)
            gdtQualFailed = ~local_gamma_difftrt_set_qual(psyrat_gui,REL,sel0,gdt_check);
        end
        refreshSensWindows(key0);
    end

    function setGdtEval(E)
        %Code review of the solfix2 diff, m1: the only place gdtEval is set
        %or cleared. The sensitivity rows carry the marks of the evaluation
        %and the header lines of the stored-record check they were built
        %under, so the cache of rows is emptied whenever either can change;
        %a window rebuilds its rows from the new state on its next refresh.
        gdtEval = E;
        gdtSensKeys = {};
        gdtSensVals = {};
    end

    function [summ,tf] = gdtCurrentSumm(summ)
        %Code review of the solfix2 diff, M1. One question to the resolver per
        %carrier (an export, a window refresh): may the label this summary
        %carries still be printed for REL as REL and the installed code are
        %now? When it may not, the label is removed from THIS copy of the
        %summary, so that every line set of the carrier (estimand lines,
        %provenance lines, on-screen note) gives the estimand without that
        %label. A label that shows no
        %validated label is never asked about (nothing to withdraw).
        %TF (second review of 0ca2128, finding 5): the decision, passed by an
        %export to psyrat_provenance_lines so that it is not asked twice;
        %true when there was nothing to ask about.
        tf = true;
        if isgammanewdiff && isstruct(summ) && isfield(summ,'gamma_difftrt_label') && ...
                ~local_gamma_difftrt_label_current(summ.gamma_difftrt_label,REL)
            summ.gamma_difftrt_label = [];
            tf = false;
        end
    end

    function T = concatVarcomp(summ)
        %Stack the per-stratum variance-component tables via the shared builder
        %(also used by the headless report), prepending the stratum label and its
        %observed trial count.
        T = psyrat_dynrel_varcomp_concat(summ);
    end

    function showVarcomp(~,~)
        summ = buildSummary();
        T = concatVarcomp(summ);
        %Unit 10c (Gamma 15/16 only): the means the gate did not certify at
        %this selection, marked in a column and named in the note (owner
        %ruling 1 of 2026-11-20). Nothing changes when none is marked.
        mlines = {};
        hasmark = false;
        if isgammanewdiff
            [Tm,mlines] = psyrat_gamma_difftrt_mark_table(T,gdtMarks(),'varcomp');
            %integ review pass 2, Blocker: the COLUMN decides, not the lines
            %(under earlier summary code mark_table returns the table as it
            %was with one note line)
            hasmark = ismember('mean_note',Tm.Properties.VariableNames);
        end
        %G125 N7: the macOS overlay scrollbar is drawn inside the LAST grid
        %column, so an empty 24 px spacer column (display only; the exports
        %write T) keeps it off the CI upper digits. 1080 px (was 960) keeps the
        %20 px slack and 18 px scrollbar allowance with the spacer and the
        %440 px Component column.
        figw = 1080;
        f = figure('Name','Dynamic reliability: variance components',...
            'NumberTitle','off','Tag','psyrat_output',...
            'Position',[200 200 figw 360]);
        %Modular cut-copula runs must disclose ON SCREEN, not only in the
        %export header: without this note a user reads rho_e,12(copula) and
        %its CI off the table with nothing saying it is a cut-posterior
        %conditional interval (2026-08-11 code review). The window grows to
        %make room only when the note is present; windows without a note keep
        %their height. All variants use the wider display-only spacer layout.
        notestr = '';
        if ~isempty(pairedNote)
            notestr=[pairedNote ' Components shown at standardized moderator zero.'];
        elseif ~isempty(summ.copula_labels)
            notestr = ['Modular CUT posterior: rho_e,12(copula) is '...
                'estimated conditionally on the retained margin draws with '...
                'no copula feedback; intervals are not full joint-posterior '...
                'credible intervals. See the exported header for the full '...
                'provenance.'];
        elseif isfield(summ,'dod_labels') && ~isempty(summ.dod_labels)
            %The nonconcurrent DoD estimand must disclose ON SCREEN for the
            %same reason the modular-cut note does: without it a user reads
            %the components off the table with nothing saying the four
            %constituents were TREATED as not measured together. Same
            %note-band mechanics. The family noun follows summ.isgamma - both
            %families reach here since the 2026-08-20 Gaussian arm, and a
            %Gaussian run must not print "Gamma margins" (the adversarial
            %pre-merge review caught exactly that hardcoding).
            if isfield(summ,'isgamma') && summ.isgamma
                famnoun = 'Gamma';
            else
                famnoun = 'Gaussian';
            end
            notestr = ['Nonconcurrent counterfactual estimand: the four '...
                'constituents are treated as not measured together, so '...
                'all six error covariances between them are zero. This '...
                'is the full Bayesian '...
                'posterior of four conditionally independent ' famnoun ...
                ' margins (no dependence module exists) - not a concurrent '...
                'reliability, and not a cut posterior. See the exported '...
                'header for the full provenance.'];
        elseif isfield(summ,'ssrho')
            %Gamma analysis 21: the two rows are not variance components of
            %the margins, and a run whose stages failed has no row at all.
            %Say ON SCREEN what the table holds (psyrat_gamma_ssrho_lines,
            %the writer of the export header), and, for a complete fit,
            %this fit's spread decision or the calibration limits that keep
            %it from being made, which the exports carry in their result
            %lines.
            ssl = psyrat_gamma_ssrho_lines(summ,'components');
            if strcmp(summ.ssrho.status,'complete')
                ssl = [ssl; psyrat_gamma_ssrho_lines(summ,'spread')];
            end
            notestr = strjoin(local_ssrho_sentences(ssl)',' ');
        end
        if isgamma29
            notestr = strtrim([notestr ' ' strjoin(psyrat_gamma29_lines(summ,'variance'),' ')]);
        end
        if isempty(notestr) && ~isempty(mlines)
            notestr = strjoin(mlines',' ');
        end
        if isfield(summ,'component_mean_notice')
            notestr = summ.component_mean_notice; %gamma 14 and 27
        end
        tablepos = [0.02 0.02 0.96 0.96];
        if ~isempty(notestr)
            %G125 N7: the note is sized from its own wrapped line count (the
            %G111 rule of showSubjTable) and the window grows by it, so the
            %table keeps its 0.85 x 360 px. A line never gets less than 21 px,
            %the native macOS R2025b pitch of this default font (a headless
            %Extent may report less).
            note = uicontrol(f,'Style','text','Units','pixels',...
                'Position',[0.02*figw 4 0.96*figw 20],...
                'HorizontalAlignment','left',...
                'Tag','psyrat_dynrel_varcomp_note','String',notestr);
            nlines = numel(textwrap(note,{notestr}));
            set(note,'String',{'X';'X'});
            ext2 = get(note,'Extent');
            set(note,'String','X');
            ext1 = get(note,'Extent');
            set(note,'String',notestr);
            em = ext2(4) - ext1(4);
            noteh = ceil((nlines + 1)*max(1.3*em, 21));
            tableh = 0.85*360;
            figh = 4 + noteh + 4 + tableh + 0.02*360; %margin, note, gap, table, top margin
            set(f,'Position',[200 200 figw figh]);
            figpos = get(f,'Position'); %lay out against the height actually given
            figh = figpos(4);
            set(note,'Position',[0.02*figw 4 0.96*figw noteh]);
            set(note,'Units','normalized'); %resizes with the window, as before
            tablepos = [0.02 (8+noteh)/figh 0.96 tableh/figh];
        end
        %Component column 440 (was 320, which cut the qualifier of "Person
        %mean<->log-sigma correlation, event 1 (reported; does not enter the
        %conversion)" natively; G125 native D). Symbol column 130 (was 90) for
        %symbols such as sigma^2_p_delta(0), which 90 px truncated (G125).
        T.estimate = round(T.estimate,4);
        shown = psyrat_gamma_withheld_text(REL,T);
        if ~iscell(shown.estimate); shown.estimate = num2cell(shown.estimate); end
        data = [cellstr(string(T.stratum)) cellstr(string(T.component)) ...
            cellstr(string(T.symbol)) shown.estimate ...
            num2cell(round(T.ci_lower,4)) num2cell(round(T.ci_upper,4))];
        cname = {'Stratum','Component','Symbol','Estimate','CI lower','CI upper'};
        cwidth = {120 440 130 80 80 80};
        if isfield(summ,'ssrho')
            %Gamma 21 has a single stratum and short symbols. Use that
            %space for its full Fisher-z component labels.
            cwidth = {90 520 100 80 80 80};
        end
        if hasmark
            %Unit 10c: the mark belongs to the Estimate (the mean) only
            data = [data cellstr(string(Tm.mean_note))];
            cname{end+1} = 'Estimate (mean) note';
            cwidth{end+1} = 230;
        end
        uitable(f,'Data',[data repmat({''},size(data,1),1)],...
            'ColumnName',[cname {''}],...
            'Units','normalized','Position',tablepos,...
            'ColumnWidth',[cwidth {24}],'Tag','psyrat_dynrel_varcomp_table');
    end

    function [M,runline] = gdtMarks()
        %Unit 10c: Q.mean_not_certified for the selection of the last
        %summary: from a gate evaluated on request for that selection when
        %there is one, else from the stored record (known only at the
        %default selection; psyrat_gamma_difftrt_gate_lines). Never throws.
        M = struct('known',false,'count',NaN,'source','','entries',{cell(0,5)}, ...
            'passed',false,'kind',0,'note','');
        %G184: whether the fit passed, for the header of the saved files
        runline = 'Fit qualification: assessment unavailable.';
        try
            if ~isempty(gdtEval) && strcmp(gdtEval.key,gdtKey) && isstruct(gdtEval.L) && ...
                    isfield(gdtEval.L,'gate_record') && ~isempty(gdtEval.L.gate_record)
                %ONE SOURCE for the mark state after an evaluation (final
                %review, Major 2): the 'evaluated' entry, given the
                %resolver's whole output, as the qualification line
                %(local_gamma_difftrt_eval_words) is, so that a gate met in
                %a fit that is not qualified reads the same in the line,
                %the details, the table and its export
                F = psyrat_gamma_difftrt_gate_lines('evaluated',REL,gdtEval.L,gdtSel,'view');
            else
                F = psyrat_gamma_difftrt_gate_lines(REL,gdtSel,gdt_check);
            end
            M = F.mean_not_certified;
            if ~isempty(F.run_line)
                runline = F.run_line;
            end
        catch err
            %one failure, one line (gdtQualFailed, above). When the
            %qualification line already reports the failure, the marks' own
            %failure is added to THAT line, and only when it happens (round
            %4: marks read from a fresh record may still be shown), with no
            %second console line; otherwise one console line of its own.
            if gdtQualFailed
                try
                    qn = findobj(psyrat_gui,'Tag','psyrat_dynrel_qualification_note');
                    add = 'The marks of uncertified means are not shown either.';
                    if ~isempty(qn) && ~contains(char(qn.String),add)
                        t = [char(qn.String) ' ' add];
                        set(qn,'String',t,'Tooltip',t);
                    end
                catch
                    %the line keeps its failure sentence
                end
            else
                fprintf('Gamma 15/16 viewer: the marks of uncertified means could not be read (%s).\n', ...
                    err.identifier);
            end
        end
    end

    function [M,Q] = gdtMarksFor(sel,key)
        %Second review of 999267d, finding 9: the marks of the selection SEL
        %with cache key KEY, for the prior-sensitivity window. That window
        %keeps the selection it was opened with (showSensitivity), which may
        %no longer be the displayed one, so gdtMarks (the displayed
        %selection) cannot serve it. The same two sources as gdtMarks: a gate
        %evaluated on request for KEY, else the stored record (known only at
        %the default selection). [] when they cannot be read, which marks
        %nothing; the window's own qualification lines, made by the same
        %function, then say that the assessment is unavailable, so the
        %failure is not reported a second time here.
        %Q (second review of 0ca2128, finding 4): the evaluated
        %qualification words of KEY when a gate evaluated for it is in force
        %([] otherwise), so that the rows' header describes the verdict whose
        %marks the rows carry.
        M = [];
        Q = [];
        try
            if ~isempty(gdtEval) && strcmp(gdtEval.key,key) && isstruct(gdtEval.L) && ...
                    isfield(gdtEval.L,'gate_record') && ~isempty(gdtEval.L.gate_record)
                F = psyrat_gamma_difftrt_gate_lines('evaluated',REL,gdtEval.L,sel,'view');
                Q = F;
            else
                F = psyrat_gamma_difftrt_gate_lines(REL,sel,gdt_check);
            end
            M = F.mean_not_certified;
        catch
            M = [];
            Q = [];
        end
    end

    function saveSurface(~,~)
        %the table psyrat_report writes, at the selection of this window (G203)
        summ = buildSummary();
        mlines = {};
        if isgammanewdiff
            [~,runline] = gdtMarks();
            mlines = {runline};
        end
        if ~isempty(summ.d_occasion_notice)
            mlines{end+1} = summ.d_occasion_notice;
        end
        exportDynrelTable(psyrat_dynrel_surface_concat(summ),summ, ...
            'dynrel_reliability_surface.xlsx','reliability surface', ...
            'Save reliability surface',false,mlines);
    end
    function saveVarcomp(~,~)
        summ = buildSummary();
        T = concatVarcomp(summ);
        %Unit 10c (Gamma 15/16 only): marked means, a column and a header
        %line; the fit's check in the header of every file (G184)
        mlines = {};
        if isgammanewdiff
            [M,runline] = gdtMarks();
            [T,mlines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
            mlines = [{runline}; mlines(:)];
        end
        exportDynrelTable(T,summ,'dynrel_variance_components.xlsx',...
            'variance components','Save variance components',false,mlines);
    end

    function T = concatSsrel(summ)
        %stack the per-stratum per-participant tables with a stratum label via the
        %shared builder (also used by the headless report). Returns [] when no
        %stratum has a per-participant table; the callers' isempty guards handle
        %both [] and an empty table identically.
        T = psyrat_dynrel_ssrel_concat(summ);
    end

    function showSubjTable(~,~)
        summ = buildSummary();
        T = concatSsrel(summ);
        if isempty(T)
            warndlg('No per-participant table available.','Subject-level');
            return;
        end
        [data,cols,widths] = local_ssrel_display(T,ndim,isgamma29);
        figw = 920;
        f = figure('Name',...
            'Dynamic reliability: per-participant',...
            'NumberTitle','off','Tag','psyrat_output',...
            'Units','pixels','Position',[200 200 figw 380]);
        tablepos = [0.02 0.02 0.96 0.96];
        participantTable = uitable(f,'Data',data,'ColumnName',cols,...
            'Units','normalized','Position',tablepos,'ColumnWidth',widths);
        fitHeading = any(strcmp(cols,'Occasions'));
        if fitHeading
            % At 65 px the classic table can elide this heading. Measure
            % the headings and keep the note and table at the same width.
            set(participantTable,'Units','pixels');
            figw = psyrat_fit_uitable(participantTable,figw,18);
            % The requested normalized margins can leave a fractional
            % client width. Keep the measured column and table widths
            % before returning the table to normalized units.
            if figw ~= ceil(figw)
                figw = ceil(figw);
                set(f,'Position',[200 200 figw 380]);
            end
            set(participantTable,'Units','normalized');
        end
        % A window manager may limit the requested width.
        measuredTable = getpixelposition(participantTable);
        figw = f.Position(3);
        %gamma non-difference subject-level designs must disclose ON SCREEN
        %what the per-participant residual is (Q8 v2, or the LEGACY
        %observation-only scheme of an unstamped saved result), not only in
        %the export header. The window changes only when the note exists.
        tlines = psyrat_gamma_target_lines(summ,true);
        %a table note: the specific sentence too (unit 10c round 2, ruling 2b)
        %(code review of the solfix2 diff, M1) the label only while it may
        %still be printed; one question for this window
        newlines = psyrat_gamma_difftrt_lines(gdtCurrentSumm(summ),true,true);
        notelines = {};
        if ~isempty(newlines)
            %Keep development status and the participant target; the selected
            %reference surface does not change this table.
            notelines = newlines([1 3:end]);
            if ~isempty(outputEvidence) && isfield(outputEvidence,'participant_mean_g')
                notelines = [notelines; {outputEvidence.design; ...
                    outputEvidence.participant_mean_g; outputEvidence.d}];
            end
            %Unit 10c: the participant SEMs whose mean is not certified (the
            %table on screen shows G and D, which are never marked; the export
            %carries the SEM columns with their marks)
            [~,mlines] = psyrat_gamma_difftrt_mark_table(T,gdtMarks(),'ssrel',gdtReltype());
            notelines = [notelines; mlines];
        elseif numel(tlines) >= 3
            notelines = tlines(3:end);
        elseif isfield(summ,'ssrho')
            %Gamma analysis 21: what the table estimates, the score length,
            %what is unresolved and what is not reported, or that nothing
            %is reported because a stage failed
            notelines = local_ssrho_sentences(psyrat_gamma_ssrho_lines(summ,'participants'));
        end
        if isgamma29
            notelines = psyrat_gamma29_lines(summ,'subjects');
        end
        added = {};
        if ~isempty(summ.coefficient)
            added{end+1,1} = local_coefficient_line(summ);
        end
        if ~isempty(summ.d_occasion_notice)
            added{end+1,1} = summ.d_occasion_notice;
        end
        % Keep the interpretation with the estimand. The final metadata
        % line remains the visible endpoint for the participant table.
        last = numel(notelines) + 1;
        if ~isempty(notelines) && startsWith(notelines{end},'Per-participant metadata:')
            last = last - 1;
        end
        notelines = notelines(:);
        notelines = [notelines(1:last-1); added; notelines(last:end)];
        if ~isempty(notelines)
            notestr = strjoin(notelines',' ');
            notepos = [measuredTable(1) 4 measuredTable(3) 20];
            linuxGammaNote = strcmp(computer,'GLNXA64') && ...
                (issubjnondiff || issubjnondiff_trt) && isfield(REL,'family') && ...
                strcmp(REL.family,'gamma');
            if linuxGammaNote
                % Classic multiline labels can clip the first text row even
                % when the box is tall enough. Use the graphics text renderer
                % with explicit insets and individual line baselines.
                if isprop(f,'AutoResizeChildren')
                    f.AutoResizeChildren = 'off';
                end
                note = axes('Parent',f,'Units','pixels','Position',notepos, ...
                    'Visible','off','Clipping','on','ClippingStyle','rectangle', ...
                    'PositionConstraint','innerposition','XLim',[0 1],'YLim',[0 1], ...
                    'XDir','normal','YDir','normal','XScale','linear','YScale','linear', ...
                    'DataAspectRatioMode','auto','PlotBoxAspectRatioMode','auto','View',[0 90], ...
                    'HitTest','off','PickableParts','none', ...
                    'CreateFcn',[], ...
                    'Tag','psyrat_dynrel_subject_target_note','UserData',notestr);
                disableDefaultInteractivity(note);
                if ~isempty(note.Toolbar)
                    note.Toolbar.Visible = 'off';
                end
                fontName = get(f,'DefaultUicontrolFontName');
                % Text supports normal and bold weight and normal and italic angle.
                fontWeight = 'normal';
                if any(strcmpi(get(f,'DefaultUicontrolFontWeight'),{'bold','demi'}))
                    fontWeight = 'bold';
                end
                fontAngle = 'normal';
                if any(strcmpi(get(f,'DefaultUicontrolFontAngle'),{'italic','oblique'}))
                    fontAngle = 'italic';
                end
                % The Linux graphics renderer's regular Helvetica fallback
                % can be too tall. Use the measured proportional face for
                % the default style when it is available.
                if strcmpi(fontName,'Helvetica') && strcmp(fontWeight,'normal') && ...
                        strcmp(fontAngle,'normal') && any(strcmpi(listfonts(),'Bitstream Charter'))
                    fontName = 'Bitstream Charter';
                end
                set(note,'FontName',fontName,'FontUnits','points','FontSize',fsize-2, ...
                    'FontWeight',fontWeight,'FontAngle',fontAngle);
                noteh = local_layout_linux_subject_note(note);
            else
                % The classic control needs 1.3 em per line plus one line
                % of slack. Its Extent adds only one em per line.
                note = uicontrol(f,'Style','text','Units','pixels',...
                    'Position',notepos,...
                    'HorizontalAlignment','left','FontSize',fsize-2,...
                    'Tag','psyrat_dynrel_subject_target_note',...
                    'String',notestr);
                nlines = numel(textwrap(note,{notestr}));
                set(note,'String',{'X';'X'});
                ext2 = get(note,'Extent');
                set(note,'String','X');
                ext1 = get(note,'Extent');
                set(note,'String',notestr);
                em = ext2(4) - ext1(4);
                noteh = ceil((nlines + 1)*1.3*em);
            end
            %bottom to top: 4 px margin, the note, a 4 px gap, the table at
            %its former height, and the former 0.02 top margin
            tableh = 0.82*380;
            figh = ceil(4 + noteh + 4 + tableh + 0.02*380);
            set(f,'Position',[200 200 figw figh]);
            if linuxGammaNote
                participantTable.Units = 'pixels';
                minimumSize = [figw figh];
                resize = @(src,~) local_resize_linux_subject_table( ...
                    src,note,participantTable,minimumSize,notepos,noteh,tableh);
                resize(f,[]);
                f.SizeChangedFcn = resize;
            else
                % Lay out against the height the window actually received.
                figh = f.Position(4);
                set(note,'Position',[note.Position(1:3) noteh]);
                set(note,'Units','normalized');
                tablepos = participantTable.Position;
                tablepos([2 4]) = [(8+noteh)/figh tableh/figh];
                set(participantTable,'Position',tablepos);
            end
        end
        if fitHeading
            movegui(f,'onscreen');
        end
    end

    function saveSubjTable(~,~)
        summ = buildSummary();
        T = concatSsrel(summ);
        if isempty(T)
            warndlg('No per-participant table available.','Subject-level');
            return;
        end
        mlines = {};
        if isgammanewdiff
            [M,runline] = gdtMarks();
            [T,mlines] = psyrat_gamma_difftrt_mark_table(T,M,'ssrel',gdtReltype());
            mlines = [{runline}; mlines(:)];
        end
        defaultname = 'dynrel_diff_subjectlevel.xlsx';
        if isnondiff, defaultname = 'dynrel_subjectlevel.xlsx'; end
        exportDynrelTable(T,summ,defaultname,...
            'per-participant reliability','Save per-participant reliability',true,mlines);
    end

    function r = gdtReltype()
        %Unit 10c: the coefficient kind of the participant table on screen
        r = 3;
        if isstruct(gdtSel) && isfield(gdtSel,'reltype') && ~isempty(gdtSel.reltype)
            r = gdtSel.reltype;
        end
    end

    % ---- Unit 10b: Gamma 15/16 prior sensitivity and fit qualification ----
    %Reached only through the two buttons that exist for Gamma 15/16.

    function showSensitivity(~,~)
        %R1: the stored prior-sensitivity rows for the selection the viewer
        %holds, in a table window. buildSummary resolves that selection as
        %for every other button; the window keeps a copy of it (and of the
        %summary, for the export header), so that changing a control later
        %cannot make one window mix two selections. The rows are read from
        %the stored record (psyrat_gamma_difftrt_sensitivity_table never
        %computes one) and turned into words by
        %psyrat_gamma_difftrt_sensitivity_rows, the same function the export
        %and psyrat_report use.
        summ = buildSummary();
        %BASE (second review of 0ca2128, finding 4): the label this selection's
        %summary resolved without the gate (cachedBaseLabel belongs to the
        %summary buildSummary just displayed), for the export at save time
        U = struct('sel',gdtSel,'key',gdtKey,'summ',summ,'base',{cachedBaseLabel});
        labels = local_stratum_labels(REL);
        f = figure('Name','Dynamic reliability: prior sensitivity',...
            'NumberTitle','off','Tag','psyrat_output','UserData',U,...
            'Position',[120 120 1240 560]);
        %R5: one stratum at a time; the selector exists only when there are
        %several strata
        if numel(labels) > 1
            uicontrol(f,'Style','text','Units','pixels','Position',[20 522 70 24],...
                'HorizontalAlignment','left','String','Stratum:');
            uicontrol(f,'Style','popupmenu','Units','pixels','Position',[90 524 240 26],...
                'String',labels,'Value',1,'Tag','psyrat_dynrel_sensitivity_stratum',...
                'Callback',@(~,~) refreshSensitivity(f));
        end
        %Round 2: two layouts of the same cells, both from
        %psyrat_gamma_difftrt_sensitivity_rows: by prior (the default; seven
        %rows, one column per cell holding "mean [lower, upper]") and by cell
        %(one line per prior and quantity, the export layout).
        uicontrol(f,'Style','text','Units','pixels','Position',[350 522 60 24],...
            'HorizontalAlignment','left','String','Layout:');
        uicontrol(f,'Style','popupmenu','Units','pixels','Position',[410 524 160 26],...
            'String',{'by prior','by cell'},'Value',1,...
            'Tag','psyrat_dynrel_sensitivity_layout',...
            'Callback',@(~,~) refreshSensitivity(f));
        uicontrol(f,'Style','push','Units','pixels','Position',[980 520 240 32],...
            'String','Save prior sensitivity table',...
            'Callback',@(~,~) saveSensitivity(f));
        %The header lines (status, selection, fitted occasion count, fit
        %qualification, reason legend) in a scrolling box. Edits are undone
        %at once: it is a display, not an input.
        uicontrol(f,'Style','edit','Max',2,'Min',0,'Units','pixels',...
            'Position',[20 376 1200 138],'HorizontalAlignment','left',...
            'FontSize',max(fsize-2,8),'Tag','psyrat_dynrel_sensitivity_note',...
            'String','','Callback',@(h,~) set(h,'String',get(h,'UserData')));
        uitable(f,'Units','pixels','Position',[20 20 1200 348],...
            'Tag','psyrat_dynrel_sensitivity_table');
        refreshSensitivity(f);
        %(review note (b)) kept so that a verdict applied later rebuilds it
        gdtSensFigs(end+1) = f;
    end

    function refreshSensitivity(f)
        %Show stratum s of the window's selection.
        U = get(f,'UserData');
        D = sensitivityRows(local_sensitivity_stratum(f),U.sel,U.key);
        note = findobj(f,'Tag','psyrat_dynrel_sensitivity_note');
        set(note,'String',D.head,'UserData',D.head);
        tab = findobj(f,'Tag','psyrat_dynrel_sensitivity_table');
        %numbers rounded to four decimals as in the variance-component
        %window; the words are those of the export
        lay = findobj(f,'Tag','psyrat_dynrel_sensitivity_layout');
        if isempty(lay) || get(lay,'Value') == 1
            %by prior: seven rows, one column per cell
            set(tab,'Data',D.wide,'ColumnName',D.wide_headers,...
                'ColumnWidth',[{40 210} repmat({170},1,numel(D.wide_headers)-5) {300 80 140}]);
        else
            set(tab,'Data',D.screen,'ColumnName',D.headers,...
                'ColumnWidth',{80 40 210 70 280 70 70 70 220 240 80 140 70 70 70 70});
        end
    end

    function D = sensitivityRows(s,sel,key)
        %The rows of stratum s at selection SEL, from the cache when this
        %selection and stratum were already read.
        ckey = sprintf('%s|s%d',key,s);
        %(second review of 999267d, finding 9) the rows carry the marks of
        %their selection, which change once the gate is evaluated on request
        %for it: rows built before that evaluation are not reused after it
        if ~isempty(gdtEval) && strcmp(gdtEval.key,key)
            ckey = [ckey '|evaluated'];
        end
        hit = find(strcmp(gdtSensKeys,ckey),1);
        if ~isempty(hit)
            D = gdtSensVals{hit};
            return
        end
        %Only the fields the table function accepts, and only when set, so
        %that an unset request takes the table's (the policy's) default.
        tsel = struct();
        if isstruct(sel)
            tsel.CI = sel.CI;
            if ~isempty(sel.obs); tsel.obs = sel.obs; end
            if ~isempty(sel.nocc); tsel.nocc = sel.nocc; end
            if ~isempty(sel.surface_target); tsel.surface_target = sel.surface_target; end
        end
        T = psyrat_gamma_difftrt_sensitivity_table(REL,s,tsel);
        %(finding 9) the marks of this selection reach the fitted-prior cells;
        %(second review of 0ca2128, finding 4) with an evaluation in force,
        %its qualification words reach the header too
        [M,Q] = gdtMarksFor(sel,key);
        D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel,gdt_check,M,Q);
        notice = psyrat_d_occasion_notice(REL,'all',s);
        if ~isempty(notice); D.head{end+1,1} = notice; end
        gdtSensKeys{end+1} = ckey;
        gdtSensVals{end+1} = D;
    end

    function saveSensitivity(f)
        %R3: the stratum on screen, through the same writer as the other
        %tables of this viewer (psyrat_replace_workbook for XLSX, the CSV
        %branch below), with the same provenance header plus the
        %sensitivity lines.
        %Second review of 0ca2128, finding 4: the rows, their qualification
        %text and the export's label come from ONE selection-specific summary
        %taken now: the window's summary with the label of the verdict in
        %force for its key at this moment, the evaluated one when a gate
        %evaluated for that key is in force (the rows then carry its marks
        %and its qualification words), else the label the summary resolved
        %without the gate. exportDynrelTable asks 'label_current' about it.
        %Review of f807153, minor 5: an evaluation in force for the window's
        %key whose label may no longer be printed (or that was made under
        %other installed summary code) is withdrawn FIRST, as Qualification
        %details withdraws it, so that the export shows the stored-record
        %text and marks without that label. When it may still be
        %printed, that decision (asked once, here) is the export's
        %decision. Without an evaluation the label is the summary's own,
        %the current one when the displayed summary is this key's.
        %Third review of a4cf4c9, finding 2: all of this is done AFTER the
        %file dialog returns (exportDynrelTable calls sensitivityExportParts
        %then), so that a change while the dialog is open cannot write a
        %stale label or verdict; before it, only the window (its selection
        %and key, in its UserData) is given.
        exportDynrelTable(@() sensitivityExportParts(f),[],'dynrel_prior_sensitivity.xlsx',...
            'prior sensitivity','Save prior sensitivity table',false,{},[]);
    end

    function [T,summ,head,lc] = sensitivityExportParts(f)
        %(third review of a4cf4c9, finding 2) the table, summary, header
        %lines and label decision of the sensitivity export of window F,
        %taken when called (after the file dialog); saveSensitivity's rules.
        U = get(f,'UserData');
        lc = [];
        if ~isempty(gdtEval) && strcmp(gdtEval.key,U.key)
            if gdtEvalCurrent(U.key)
                lc = true;
            else
                withdrawEvaluation(U.key,U.sel);
            end
        end
        summ = U.summ;
        if ~isempty(gdtEval) && strcmp(gdtEval.key,U.key)
            summ.gamma_difftrt_label = gdtEval.L;
        elseif strcmp(cachedKey,U.key)
            summ.gamma_difftrt_label = cachedBaseLabel;
        elseif isfield(U,'base')
            summ.gamma_difftrt_label = U.base;
        end
        D = sensitivityRows(local_sensitivity_stratum(f),U.sel,U.key);
        T = D.table;
        head = D.head;
    end

    function showQualification(~,~)
        %R4: the stored fit qualification in full, for the selection of the
        %last summary displayed: the verdict, each stratum's sampler and
        %per-quantity criteria with counts, the refit history, and the list
        %of the quantities that failed in the final fit's gate.
        %Second review of 999267d, finding 5: the selection and its key are
        %captured TOGETHER, here, and everything this window shows or obtains
        %belongs to that pair. Creating the window below, the question dialog
        %in offerGateEvaluation and its drawnow are points at which MATLAB
        %runs callbacks queued meanwhile (this button's callback is
        %interruptible, MATLAB's default), and a queued Plot or Show press
        %rebuilds the summary and changes gdtSel and gdtKey before this
        %callback ends.
        sel0 = gdtSel;
        key0 = gdtKey;
        %Second review of 0ca2128, finding 3: the formatted lines of an
        %evaluation are reused only while its label may still be printed
        %('label_current', asked once for this window). Otherwise the
        %evaluation is cleared (setGdtEval), the displayed summary gets back
        %the label it resolved without the gate, and the main window's line
        %and note are set from the stored records and that label: the
        %details and the main line then give the recorded qualification,
        %and the evaluation may be asked for again. Review of f807153: also
        %when it was made under other installed summary code, whatever its
        %label (minor 6), and the open sensitivity windows of the key are
        %refreshed (minor 4); both in gdtEvalCurrent and withdrawEvaluation.
        if ~isempty(gdtEval) && strcmp(gdtEval.key,key0) && ~gdtEvalCurrent(key0)
            withdrawEvaluation(key0,sel0);
        end
        G = psyrat_gamma_difftrt_gate_lines(REL,sel0,gdt_check);
        if ~isempty(gdtEval) && strcmp(gdtEval.key,key0)
            G.lines = [gdtEval.lines; {''}; ...
                {'The stored record (fit time, default selection):'}; G.lines];
        end
        f = figure('Name','Dynamic reliability: fit qualification',...
            'NumberTitle','off','Tag','psyrat_output',...
            'Position',[160 160 1000 540]);
        uicontrol(f,'Style','edit','Max',2,'Min',0,'Units','pixels',...
            'Position',[20 260 960 260],'HorizontalAlignment','left',...
            'FontSize',max(fsize-2,8),'Tag','psyrat_dynrel_qualification_details',...
            'String',G.lines,'UserData',G.lines,...
            'Callback',@(h,~) set(h,'String',get(h,'UserData')));
        uitable(f,'Units','pixels','Position',[20 20 960 230],...
            'Tag','psyrat_dynrel_qualification_failed','Data',G.failed,...
            'ColumnName',{'Stratum','Quantity that failed','Outcome','Reason codes'},...
            'ColumnWidth',{100 380 80 380});
        offerGateEvaluation(f,G.lines,sel0,key0);
    end

    function offerGateEvaluation(f,stored_lines,sel0,key0)
        %Unit 9b (external review u09, finding 4; a READING for the owner: on
        %request only, never automatic). The summary never evaluates the gate
        %(the gate calls the summary), so a selection whose stored verdict
        %cannot be reused has no current-selection verdict although every provenance
        %check passed (the resolver's first reason
        %'gate_not_evaluated_for_selection'). Here the user may ask for the
        %evaluation, at the selection the summary resolved.
        %SEL0 and KEY0 (second review of 999267d, finding 5): the selection
        %and key the details window was opened for. The offer, the
        %evaluation and its words belong to them, never to the live gdtSel
        %and gdtKey, and the completed verdict is applied only while the
        %displayed summary is still the one of KEY0.
        try
            %offered only while the displayed summary is still the one of KEY0
            if ~isgammanewdiff || isempty(cachedSumm) || ~strcmp(gdtKey,key0) || ...
                    ~strcmp(cachedKey,key0) || ...
                    (~isempty(gdtEval) && strcmp(gdtEval.key,key0))
                return
            end
            L = [];
            if isfield(cachedSumm,'gamma_difftrt_label')
                L = cachedSumm.gamma_difftrt_label;
            end
            own = 'analysis15';
            if strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt')
                own = 'analysis16';
            end
            %no resolved label (the resolver could not be called): nothing to
            %offer, and nothing to say (unit 9b round 2, minor d)
            if ~(isstruct(L) && isscalar(L) && isfield(L,own) && isfield(L,'selection'))
                return
            end
            A = L.(own);
            if ~(strcmp(A.status,'development_only') && ~isempty(A.reasons) && ...
                    strcmp(A.reasons{1},'gate_not_evaluated_for_selection'))
                return
            end
            answer = questdlg(['No gate verdict is known for this selection. Evaluate the ' ...
                'sampler and precision gate now? This takes about one to two minutes.'], ...
                'Fit qualification','Evaluate','Not now','Not now');
            if ~strcmp(answer,'Evaluate')
                return
            end
            %Code review of the solfix2 diff, note (a): callbacks queued while
            %the question was open may have displayed another selection. The
            %request is then discarded HERE, before one to two minutes of
            %evaluation; the check after the evaluation stays, for a press
            %run at the drawnow below.
            if ~(strcmp(gdtKey,key0) && strcmp(cachedKey,key0) && ~isempty(cachedSumm))
                fprintf(['Gamma 15/16 viewer: the gate evaluation on request was not ' ...
                    'started, because another selection was displayed while the question ' ...
                    'was open; open Qualification details again to evaluate the ' ...
                    'displayed selection.\n']);
                return
            end
            set(f,'Pointer','watch');
            drawnow;
            Lnew = psyrat_gamma_difftrt_qualification(REL,L.selection, ...
                local_gamma_difftrt_gi_opts(gdt_gi,struct()));
            %(finding 5) The question dialog and the drawnow above run queued
            %callbacks, which may have displayed another selection meanwhile.
            %The verdict belongs to KEY0 and is applied only while the
            %displayed summary is still the one of KEY0; otherwise it is
            %discarded, said in one console line, and the details window
            %keeps the stored record's lines (it may be asked for again).
            if ~(strcmp(gdtKey,key0) && strcmp(cachedKey,key0) && ~isempty(cachedSumm))
                fprintf(['Gamma 15/16 viewer: the gate evaluated on request was not ' ...
                    'applied, because another selection was displayed while it ran; ' ...
                    'open Qualification details again to evaluate the displayed ' ...
                    'selection.\n']);
                if isvalid(f)
                    set(f,'Pointer','arrow');
                end
                return
            end
            [line,lines] = local_gamma_difftrt_eval_words(Lnew,own,REL,sel0);
            %(review of f807153, minor 6) with the installed summary digest it
            %was made under: the one the resolver hashed when it did (third
            %review of a4cf4c9, finding 1), else the last stored-record
            %check's
            %(review of 79d0405) when the resolver hashed the installed code
            %(certificates.checked, always so on this path: the offer needs
            %a label whose provenance passed), the evaluation is bound to THAT
            %digest, also when it is '' (the summary certificate was
            %unavailable during the evaluation); falling back to the earlier
            %check's digest there bound an unconfirmed evaluation to code it
            %was not shown to have run under, and published it.
            gdig = local_check_digest(gdt_check);
            try
                if isequal(Lnew.certificates.checked,true)
                    gdig = Lnew.certificates.summary_digest;
                end
            catch
                %the stored-record check's digest stands
            end
            setGdtEval(struct('key',key0,'L',Lnew,'line',line,'lines',{lines}, ...
                'summary_digest',gdig));
            %Third review of a4cf4c9, finding 1: the new evaluation is checked
            %as a reused one is (gdtEvalCurrent: the installed summary code is
            %still the one it was made under, and its label may still be
            %printed) BEFORE it reaches the main window or the details; if
            %not, the withdrawn state is published instead.
            if ~gdtEvalCurrent(key0)
                withdrawEvaluation(key0,sel0);
                if isvalid(f)
                    h = findobj(f,'Tag','psyrat_dynrel_qualification_details');
                    set(h,'String',stored_lines,'UserData',stored_lines);
                    set(f,'Pointer','arrow');
                end
                return
            end
            applyGateEvaluation();
            %Code review of the solfix2 diff, note (b): an open prior-
            %sensitivity window of this selection would keep showing means
            %unmarked that its own export (rebuilt from the emptied cache)
            %now marks. Its rows are rebuilt here, from the new verdict.
            refreshSensWindows(key0);
            if isvalid(f)
                h = findobj(f,'Tag','psyrat_dynrel_qualification_details');
                alltext = [lines; {''}; {'The stored record (fit time, default selection):'}; ...
                    stored_lines];
                set(h,'String',alltext,'UserData',alltext);
                set(f,'Pointer','arrow');
            end
        catch err
            fprintf('Gamma 15/16 viewer: the gate evaluation on request failed (%s).\n', ...
                err.identifier);
            if isvalid(f)
                set(f,'Pointer','arrow');
            end
        end
    end

    function exportDynrelTable(T,summ,defaultfn,label,dlgtitle,isperpart,extrahead,lc)
        %Write a dynamic-reliability table to XLSX or CSV with a metadata header,
        %mirroring the Mac-safe writecell/writetable pattern used by the standard
        %viewers (see psyrat_dod_varcompt.m). XLSX is offered first so the default
        %extension matches the standard viewers; CSV remains available.
        %
        %isperpart says whether T is the PER-PARTICIPANT table (true) or the
        %variance-component table (false). It gates the conditional-estimand
        %header line, which describes the per-participant table specifically and
        %must not be written onto the variance-component export. It is a property
        %of the table being written, NOT of the run - gating it on a run-level
        %flag such as issubj puts the line on both exports.
        if nargin < 6; isperpart = false; end
        %Unit 10b: EXTRAHEAD, the table's own header lines (the prior-
        %sensitivity export passes its status, selection, qualification and
        %reason lines), written after the provenance lines. Absent for every
        %other export, whose header is therefore unchanged.
        if nargin < 7; extrahead = {}; end
        [fn,pth] = uiputfile(...
            {'*.xlsx','Excel file (*.xlsx)';'*.csv','CSV file (*.csv)'},...
            dlgtitle,defaultfn);
        if isequal(fn,0); return; end
        outfile = fullfile(pth,fn);
        [~,~,ext] = fileparts(outfile);
        %Third review of a4cf4c9, finding 2: T may be a function handle that
        %returns the table, summary, extra header lines and label decision;
        %it is called only now, after the file dialog returned.
        issens = isa(T,'function_handle');   %the prior-sensitivity file
        if issens
            [T,summ,extrahead,lc] = T();
        end
        %Code review of the solfix2 diff, M1: ONE question per export to the
        %resolver ('label_current'), and its answer serves every line set of
        %this header. When the label may not be printed any more (other
        %installed code, other gate inputs), it is removed from this copy of
        %the summary, so that the estimand lines below and the provenance
        %lines further down both omit that label. This covers the
        %sensitivity export, whose summary was captured when its window
        %opened.
        %LC (review of f807153, minor 5): a decision the caller already took
        %for this export (saveSensitivity, for an evaluation in force); it
        %is then not asked again.
        if nargin >= 8 && islogical(lc) && isscalar(lc)
            gdt_lc = lc;
            if ~gdt_lc && isfield(summ,'gamma_difftrt_label')
                summ.gamma_difftrt_label = [];
            end
        else
            [summ,gdt_lc] = gdtCurrentSumm(summ);
        end

        %metadata header (one row-cell per line); writecell(head',...) writes each
        %entry down its own spreadsheet row. Two trailing blanks for spacing.
        head = {};
        head{end+1} = sprintf('PsyRAT dynamic reliability: %s',label);
        head{end+1} = sprintf('Generated: %s',datestr(clock));
        if isfield(psyrat_data,'ver')
            head{end+1} = psyrat_versionline(psyrat_data);
        end
        head{end+1} = sprintf('Dataset: %s',REL.filename);
        head{end+1} = sprintf('Dimensions (standardized): %s',dimstr);
        if isfield(REL,'nchains') && isfield(REL,'niter')
            head{end+1} = psyrat_iterline(REL);
        end
        head{end+1} = sprintf('Credible interval: %.3g',summ.ci);
        %the nonconcurrent DoD estimand lines apply in EVERY family (gamma
        %location-scale and, since the 2026-08-20 owner ruling, Gaussian), so
        %the DoD tests run BEFORE the family branch: a Gaussian DoD result
        %(summ.isgamma false) would otherwise fall through to the generic
        %typical-person line and silently drop the "reference curve only" and
        %per-participant conditional sentences. The wording is identical
        %across families - the per-cell log residual SD conditioning
        %statement is true for both, because the scale submodel is log-linked
        %in both (development formula audit, section 26).
        %
        %The nonconcurrent DoD surfaces (analyses 28/29) are the
        %TYPICAL-PERSON estimand - all person effects, location AND scale, at
        %zero. Presence-keyed on the dod_labels carrier, matching the
        %disclosure doctrine.
        isdodsum = isfield(summ,'dod_labels') && ~isempty(summ.dod_labels);
        %B15 (2026-08-16): the DoD designs are identified by the ANALYSIS
        %string, not by the labels carrier. A DoD result whose dod_labels
        %is missing (damaged or pre-release stored file) must NOT fall
        %through to a family branch's estimand sentence - decline to assert
        %an estimand instead, mirroring the string-keyed DEGRADED fallback
        %psyrat_provenance_lines carries for the identical condition.
        %Mirrors psyrat_report.
        isdodrun = any(strcmp(REL.analysis, ...
            {'ic_dodiff_dynrel_sserrvar','ic_dodiff_dynrel_sserrvar_trt'}));
        if isdodsum
            head{end+1} = ['Estimand: surface = typical person (all '...
                'person effects at zero); reference curve only - the '...
                'per-participant table is the primary output'];
            if isperpart
                head{end+1} = ['Estimand: per-participant table = '...
                    'conditional on each person''s own per-cell log '...
                    'residual SDs, at their own dimension value(s)'];
            end
        elseif isdodrun
            head{end+1} = ['Estimand: cannot be determined from this '...
                'stored result - the dod_labels carrier is missing '...
                '(damaged or pre-release file); see the provenance '...
                'lines for the string-keyed disclosure'];
            if isperpart
                %same degraded arm as the surface line: without the
                %carrier, the per-participant estimand sentence would
                %otherwise claim a family branch's conditional wording
                head{end+1} = ['Estimand: per-participant table = '...
                    'undetermined without the dod_labels carrier (see '...
                    'the surface line above)'];
            end
        elseif isfield(summ,'gamma_difftrt_target') && ~isempty(summ.gamma_difftrt_target)
            head = [head, psyrat_gamma_difftrt_lines(summ,isperpart)'];
        elseif isfield(summ,'gamma_target') && ~isempty(summ.gamma_target)
            %gamma NON-difference designs (11/26/14/27): the explicit Q9/Q8
            %target contract on the summary names the surface target (primary
            %or companion), the per-participant conditioning set and remainder
            %scheme (including a LEGACY unstamped analysis-27 result), and the
            %count sources. One shared writer, also used by psyrat_report and
            %the figure caption, so the three cannot drift.
            head = [head, psyrat_gamma_target_lines(summ,isperpart)'];
        elseif isfield(summ,'ssrho')
            %Gamma analysis 21 (participant-specific residual correlation):
            %the lines of the table being written. Tested BEFORE the generic
            %gamma branch below, whose surface and cut-copula sentences
            %describe other designs. Shared writer with psyrat_report and
            %the figure caption.
            if isperpart
                head = [head, psyrat_gamma_ssrho_lines(summ,'participants')'];
            else
                head = [head, psyrat_gamma_ssrho_lines(summ,'components')'];
            end
        elseif isfield(summ,'isgamma') && summ.isgamma
            %Remaining gamma designs (two-event difference / copula): neither
            %gamma parameterization has a delta_p, so the Gaussian typical-person
            %label never applies: the surface is marginal over the person scale
            %population, and the per-participant table exported alongside it is
            %the complementary CONDITIONAL read-out. Say which is which.
            %
            %WHAT the two marginalize and condition on DIFFERS, so the wording
            %below is branched rather than shared. Under gammascale = 1 there is
            %no log-residual submodel at all and the person quantity is the
            %log-nu dispersion. Under gammascale = 2 there IS one - that is the
            %whole change - and the per-participant table conditions on each
            %person's own log RESIDUAL SD. Their own log-mean does not enter it,
            %because the residual is decoupled from the mean there
            %(psyrat_ssrel_dynrel_gamma_ls). Mirrors psyrat_report.
            isls = isfield(summ,'isgamma_ls') && summ.isgamma_ls;
            %G139: the CONCURRENT cut-copula designs (analyses 19 and 20)
            %share this branch with the nonconcurrent ones (12 and 13) but
            %their surface adds a cross-event residual (copula) covariance,
            %which since G150 is the population average of the within-cell
            %covariance over the person location, person scale and other
            %location effects, plus a mean-surface interaction cross term that is a
            %population quantity, while the residual variance stays averaged
            %over the person residual-SD heterogeneity. Name what each term
            %averages over; psyrat_report explains the terms. Keyed on the copula carrier (REL.out.copula, which fills
            %summ.copula_labels), never on the location-scale flag alone.
            %Labels only. Mirrors psyrat_report.
            hascop = (isfield(summ,'copula_labels') && ~isempty(summ.copula_labels)) || ...
                (isfield(REL,'out') && isstruct(REL.out) && isfield(REL.out,'copula'));
            if isfield(REL.out,'rho_e') && strcmp(REL.analysis,'ic_diff_dynrel_trt_rescor')
                head{end+1} = ['Development-only Gamma 18 assumes matched trial positions across events, participants and visits and shared event shapes. ' ...
                    'The pooled residual includes the three-way mean interaction and paired observation covariance. Unverified raw means appear as NaN.'];
            elseif isfield(REL.out,'rho_e') && strcmp(REL.analysis,'ic_diff_dynrel_rescor')
                head{end+1} = ['Experimental Gamma 17 uses trial positions to match events. Raw variance and covariance intervals have no reported means. ' ...
                    'Under the fitted priors, raw variance, covariance and residual SD means are unavailable.'];
            elseif isls && hascop
                head{end+1} = ['Estimand: surface = population average (gamma '...
                    'location-scale concurrent copula design). Residual variance: '...
                    'observation part averaged over person residual-SD '...
                    'heterogeneity, plus the mean-surface interaction term (a '...
                    'population quantity). Person and '...
                    'facet variances and their cross-event covariances: population '...
                    'quantities from the mean submodel. Cross-event residual '...
                    'covariance: copula part averaged over the person location '...
                    'effects, the person scale effects and the other location '...
                    'effects (the population average of the within-cell '...
                    'covariance) plus the '...
                    'mean-surface interaction cross term (a population quantity)'];
            elseif isls
                head{end+1} = ['Estimand: surface = population average over '...
                    'person residual-SD heterogeneity (gamma location-scale)'];
            else
                head{end+1} = ['Estimand: surface = population average over person '...
                    'dispersion (gamma estimand #2)'];
            end
            if isperpart
                if isls && hascop
                    %the concurrent per-participant calculators set the copula
                    %covariance at each participant's own expected means and
                    %own residual SD (mu_ss and er_ss). Mirrors psyrat_report.
                    head{end+1} = ['Estimand: per-participant table = conditional '...
                        'on each person''s own log residual SD; cross-event '...
                        'residual covariance: copula part at each person''s own '...
                        'expected means and own residual SD plus the mean-surface '...
                        'interaction cross term (a population quantity)'];
                elseif isls
                    head{end+1} = ['Estimand: per-participant table = conditional '...
                        'on each person''s own log residual SD'];
                else
                    head{end+1} = ['Estimand: per-participant table = conditional on '...
                        'each person''s own log-mean and log-nu'];
                end
            end
        else
            head{end+1} = psyrat_gaussian_dynrel_estimand(summ,isperpart,REL.analysis);
        end
        %D-study n' the reliability surface was evaluated at, one line per
        %stratum, from the RESOLVED counts in summ.strata (.obs/.obs_ev/
        %.nocc). Nothing in the export previously recorded these, and the S17
        %curve-description lines appended below (emitted only for the gamma
        %subject-level dynamic difference design, analysis 13 -- the
        %psyrat_provenance_lines gate is an exact match on
        %'ic_diff_dynrel_sserrvar') describe the curve as using the median n',
        %which is only true without an override -- so under an override a
        %reader could not tell what the surface was evaluated at (pre-existing
        %gap adjudicated 2026-08-11). The gamma difference variant, and since
        %G148 the Gaussian non-concurrent one with a resolved pair, computes at
        %PER-EVENT n' (st.obs_ev); report the exact pair when the two differ,
        %since the scalar st.obs is then their mean and names a count neither
        %event has (the same rationale as psyrat_dynrel_varcomp_concat's
        %per-event columns; when the pair is equal the scalar IS both events'
        %count, so the plain line suffices).
        if isfield(summ,'obs_request') && ~isempty(summ.obs_request)
            src = 'user override';
        else
            src = 'default: per-stratum median';
        end
        if isgamma29
            head = [head, psyrat_gamma29_lines(summ,'export')'];
        end
        for s = 1:numel(summ.strata)
            if isgamma29
                % The dedicated header already gives both full vectors.
                break
            end
            if isfield(summ,'ssrho')
                %Gamma analysis 21 has no reliability surface; the score
                %length of its participant table is stated by the lines of
                %psyrat_gamma_ssrho_lines above
                break
            end
            st = summ.strata(s);
            if isfield(st,'obs_ev') && numel(st.obs_ev) == 4
                %DoD variants: four per-cell counts, always itemized (the
                %scalar is their mean and rarely names a count any cell has)
                nstr = sprintf(['cell 1 = %d, cell 2 = %d, cell 3 = %d, '...
                    'cell 4 = %d (%s)'],st.obs_ev(1),st.obs_ev(2),...
                    st.obs_ev(3),st.obs_ev(4),src);
            elseif isfield(st,'obs_ev') && numel(st.obs_ev) == 2 && ...
                    st.obs_ev(1) ~= st.obs_ev(2)
                nstr = sprintf('event 1 = %d, event 2 = %d (%s)',...
                    st.obs_ev(1),st.obs_ev(2),src);
            else
                nstr = sprintf('%d (%s)',st.obs,src);
            end
            if ~isempty(st.nocc)
                nstr = sprintf('%s; n'' (occasions): %d',nstr,st.nocc);
            end
            head{end+1} = sprintf(...
                'Reliability surface n'' (trials), stratum %s: %s',...
                char(string(st.label)),nstr); %#ok<AGROW>
        end
        if ~isempty(summ.coefficient) && ~issens
            head{end+1} = ['Reliability coefficient: ' summ.coefficient];
        end
        %run provenance (seed/engine/priors/convergence); fail-open
        %Unit 9: the provenance lines carry the label of the summary this
        %export displays, so that one export never holds two labels. SUMM
        %here is the copy gdtCurrentSumm checked at the top of this export
        %with the resolver's 'label_current' service: when the service said
        %its label may not be printed any more (the
        %gate inputs or the installed summary code it was resolved with no
        %longer hold), the label was removed there, so these provenance lines
        %and the estimand lines above both omit that label (code review
        %of the solfix2 diff, M1; second review of 999267d, findings 4 and 7).
        gdt_pdata = psyrat_data;
        if isfield(summ,'gamma_difftrt_label')
            gdt_pdata.gamma_difftrt_label = summ.gamma_difftrt_label;
        end
        %(second review of 0ca2128, finding 5) this export's decision, taken
        %once above; provenance follows it and does not ask again
        head = [head, psyrat_provenance_lines(gdt_pdata,'label_current',gdt_lc)'];
        if isperpart && ~isempty(summ.d_occasion_notice)
            head{end+1} = summ.d_occasion_notice;
        end
        if ~isempty(extrahead)
            head = [head, reshape(extrahead,1,[])];
        end
        if isfield(summ,'component_mean_notice')
            head{end+1} = summ.component_mean_notice;
        end
        head = [head, psyrat_quadrature_line(summ.strata)];
        head{end+1} = '';
        head{end+1} = '';
        T = psyrat_gamma_withheld_text(REL,T);

        if strcmpi(ext,'.xlsx')
            %a fresh, checked workbook replaces the chosen file (G110); a
            %refused save raises, so the "Saved" line below is not printed
            psyrat_replace_workbook(outfile,head',T,numel(head));
        else
            %CSV: write the header lines, then append the table (its own column
            %names + data) so arbitrary table columns are handled robustly.
            %'WriteMode','append' defaults WriteVariableNames to false, so force
            %it on to keep the column-name header row (matching the .xlsx branch
            %and the headless psyrat_write_table writer).
            fid = psyrat_open_csv(outfile);
            for i = 1:numel(head)
                hline = head{i};
                %quote per the CSV convention (B19): a line carrying a comma,
                %a quote, a CR or an LF must stay ONE spreadsheet field, or the
                %header the on-screen note points readers to arrives
                %scattered across columns or records. Other lines stay
                %byte-identical. The XLSX branch is checked separately.
                if contains(hline,',') || contains(hline,'"') || contains(hline,newline) || contains(hline,char(13))
                    hline = ['"' strrep(hline,'"','""') '"'];
                end
                fprintf(fid,'%s\n',hline);
            end
            fclose(fid);
            writetable(T,outfile,'WriteMode','append','WriteVariableNames',true);
        end
        fprintf('Saved %s to %s\n',label,outfile);
    end

end

function local_resize_linux_subject_table(f,note,tb,minimumSize,openingNote,noteHeight,tableHeight)
% Keep the fitted opening viewport as the minimum. Reconcile the actual
% text height and table in pixels after a width change.
busyKey = 'psyrat_subject_table_resizing';
if isappdata(f,busyKey) || ~isgraphics(note,'axes') || ~isgraphics(tb)
    return
end
setappdata(f,busyKey,true);
release = onCleanup(@() rmappdata(f,busyKey)); %#ok<NASGU>
position = f.Position;
targetSize = max(position(3:4),minimumSize);
width = openingNote(3) + (targetSize(1) - minimumSize(1));
if note.Position(3) ~= width
    note.Position(3) = width;
    local_layout_linux_subject_note(note);
end
heightChange = note.Position(4) - noteHeight;
targetSize(2) = max(targetSize(2),minimumSize(2) + heightChange);
if any(targetSize ~= position(3:4))
    position(3:4) = targetSize;
    f.Position = position;
    % Restoring the fitted minimum after a drag from the left or bottom
    % can put the opposite edge beyond the monitor.
    movegui(f,'onscreen');
end
actualSize = f.Position(3:4);
if actualSize(1) ~= targetSize(1) || actualSize(2) < targetSize(2)
    error('PsyRAT:ParticipantDisclosureViewport', ...
        'The figure cannot provide the requested viewport for the complete per-participant disclosure.');
end
% The original normalized table bottom (8 + note height)/figure height
% included MATLAB's one-based origin when converted to pixels.
tableBottom = 1 + 8 + note.Position(4);
tb.Position = [openingNote(1) tableBottom width ...
    tableHeight+(actualSize(2)-minimumSize(2))-heightChange];
end

function noteHeight = local_layout_linux_subject_note(note)
% Use native glyph extents for wrapping and clearance at the current width.
% Keep the full disclosure verbatim in the axes and across the visible rows.
horizontalInset = 4;
verticalInset = 8;
xLimits = [horizontalInset floor(note.Position(3))-horizontalInset];
if xLimits(2) <= xLimits(1)
    error('PsyRAT:ParticipantDisclosureViewport', ...
        'The per-participant disclosure has no room for text within its insets.');
end
tag = 'psyrat_dynrel_subject_target_note_line';
delete(findall(note,'Type','text','Tag',tag));
f = ancestor(note,'figure');
row = text('Parent',note,'Units','pixels','Position',[1+horizontalInset 1 0], ...
    'FontUnits',note.FontUnits,'FontSize',note.FontSize,'FontName',note.FontName, ...
    'FontWeight',note.FontWeight,'FontAngle',note.FontAngle, ...
    'Color',get(f,'DefaultUicontrolForegroundColor'), ...
    'Interpreter','none','HorizontalAlignment','left','VerticalAlignment','baseline', ...
    'Rotation',0,'CreateFcn',[], ...
    'HitTest','off','PickableParts','none','Clipping','on','Tag',tag,'Visible','off');
% Share a baseline grid through the standard 11-point disclosure size.
% Measure in the actual face and let the grid grow for larger text.
row.FontSize = max(note.FontSize,11);
row.String = 'X';
one = row.Extent;
row.String = {'X'; 'X'};
two = row.Extent;
gridEm = two(4) - one(4);
row.FontSize = note.FontSize;
if ~isfinite(gridEm) || gridEm <= 0
    error('PsyRAT:ParticipantDisclosureMetrics', ...
        'MATLAB did not report a usable line increment for the per-participant disclosure.');
end

remaining = note.UserData;
rows = gobjects(0,1);
above = 0;
below = 0;
while ~isempty(remaining)
    if ~isempty(rows)
        row = copyobj(rows(1),note);
    end
    % Find the longest prefix that fits. Prefer a word boundary, but
    % preserve every character even when a long identifier has to wrap.
    left = 1;
    right = numel(remaining);
    while left < right
        mid = ceil((left + right)/2);
        row.String = remaining(1:mid);
        extent = row.Extent;
        if local_subject_line_fits(extent,xLimits)
            left = mid;
        else
            right = mid - 1;
        end
    end
    split = left;
    if split < numel(remaining) && remaining(split) ~= ' '
        boundary = find(remaining(1:split) == ' ',1,'last');
        if ~isempty(boundary)
            split = boundary;
        end
    end
    row.String = remaining(1:split);
    remaining = remaining(split+1:end);
    extent = row.Extent;
    if ~local_subject_line_fits(extent,xLimits)
        error('PsyRAT:ParticipantDisclosureMetrics', ...
            'A per-participant disclosure line cannot fit within the available text area.');
    end
    above = max(above,extent(2) + extent(4) - row.Position(2));
    below = max(below,row.Position(2) - extent(2));
    rows(end+1,1) = row; %#ok<AGROW>
end
pitch = ceil(max(1.5*gridEm,above + below + 2));
textHeight = ceil(above) + ceil(below) + (numel(rows)-1)*pitch;
noteHeight = max(ceil((numel(rows)+1)*1.3*gridEm),textHeight + 2*verticalInset + 1);
note.Position(4) = noteHeight;
firstBaseline = noteHeight - verticalInset - ceil(above);
for line = 1:numel(rows)
    rows(line).Position(2) = firstBaseline - (line-1)*pitch;
    rows(line).Visible = 'on';
end
end

function fits = local_subject_line_fits(extent,xLimits)
fits = all(isfinite(extent)) && all(extent(3:4) > 0) && ...
    extent(1) >= xLimits(1) && extent(1) + extent(3) <= xLimits(2);
end

function [data,cols,widths] = local_ssrel_display(T,ndim,isgamma29)
%Assemble the per-participant table for the uitable view. Generalizability
%(phi_rho,s) and dependability (phi_delta,s) point estimates with credible
%bounds, per subject, at each subject's own standardized dimension value. The
%difference variants carry per-event trial counts (trls1/trls2); the
%non-difference subject-level variants (analyses 26/27) carry a single trial
%count (trls), plus an occasion count (occs) for the two-facet variant.
strat = cellstr(string(T.stratum));
idc = cellstr(string(T.id));
r = @(x) num2cell(round(x,3));
vn = T.Properties.VariableNames;

%leading standardized-dimension column(s)
if ndim == 2
    zdata = [r(T.z1) r(T.z2)];
    zcols = {'z1','z2'};
else
    zdata = r(T.z1);
    zcols = {'z1'};
end

%trial (and occasion) count column(s): per-CELL (four) for the DoD variants -
%tested FIRST, because a DoD table also carries trls1/trls2 and the two-column
%branch would silently show half its cells; per-event for the two-event
%difference variants; a single trial count for the non-difference one-facet
%variant; the per-occasion trial count plus the occasion count for the
%non-difference two-facet variant.
if ismember('trls4',vn)
    ndata = [num2cell(T.trls1) num2cell(T.trls2) ...
        num2cell(T.trls3) num2cell(T.trls4)];
    ncols = {'Trials 1','Trials 2','Trials 3','Trials 4'};
    if ismember('occs1',vn)
        %all four per-cell occasion counts - one column would silently show
        %cell 1's count for all cells, the same failure the trls4-first
        %ordering above exists to prevent
        ndata = [ndata num2cell(T.occs1) num2cell(T.occs2) ...
            num2cell(T.occs3) num2cell(T.occs4)];
        ncols = [ncols {'Occ 1','Occ 2','Occ 3','Occ 4'}];
    end
elseif ismember('trls1',vn)
    ndata = [num2cell(T.trls1) num2cell(T.trls2)];
    ncols = {'Trials 1','Trials 2'};
elseif ismember('occs',vn)
    ndata = [num2cell(T.trls) num2cell(T.occs)];
    ncols = {'Trials/occ','Occasions'};
else
    ndata = num2cell(T.trls);
    ncols = {'Trials'};
end

cdata = [r(T.gen_pt) r(T.gen_ll) r(T.gen_ul) r(T.dep_pt) r(T.dep_ll) r(T.dep_ul)];
ccols = {'G(z)','G low','G high','D(z)','D low','D high'};

data = [strat idc zdata ndata cdata];
cols = [{'Stratum','ID'} zcols ncols ccols];
widths = num2cell([90 70 repmat(65,1,numel(cols)-2)]);
if isgamma29
    % Make withheld means legible, including on the first page of a wide
    % table. Keep undefined intervals separate from the mean decision.
    [own,ownNames] = local_gamma29_coefficients(T,'','');
    [proj,projNames] = local_gamma29_coefficients(T,'_std','Std ');
    flags = [compose("%d/%d",round(T.invalid_frac.*T.n_draws),T.n_draws) ...
        compose("%d/%d",round(T.invalid_frac_std.*T.n_draws),T.n_draws)];
    counts = [compose("%d/%d/%d/%d",T.trls1_std,T.trls2_std,T.trls3_std,T.trls4_std) ...
        compose("%d/%d/%d/%d",T.occs1_std,T.occs2_std,T.occs3_std,T.occs4_std)];
    data = [strat idc zdata own cellstr(flags) ndata num2cell(T.n_floored) ...
        num2cell(T.n_floored_occ) proj cellstr(counts)];
    cols = [{'Stratum','ID'} zcols ownNames {'Flagged','Std flagged'} ncols ...
        {'Trial floors','Visit floors'} projNames {'Std trials 1-4','Std visits 1-4'}];
    widths = num2cell([90 80 repmat(68,1,numel(zcols)) ...
        repmat(98,1,numel(ownNames)) 100 105 repmat(78,1,numel(ncols)) ...
        100 100 repmat(114,1,numel(projNames)) 150 150]);
end
end

function [data,cols] = local_gamma29_coefficients(T,suffix,prefix)
held = startsWith(T.(['gd_mean_status' suffix]),"withheld");
data = cell(height(T),0);
cols = {};
for k = {'gen','dep'}
    stem = k{1};
    name = [prefix upper(stem(1))];
    values = T{:,{[stem '_pt' suffix],[stem '_ll' suffix],[stem '_ul' suffix]}};
    cells = num2cell(round(values,3));
    cells(~isfinite(values)) = {'Missing'};
    cells(held,1) = {'Withheld'};
    data = [data cells]; %#ok<AGROW>
    cols = [cols {[name ' mean'],[name ' low'],[name ' high']}]; %#ok<AGROW>
end
for k = {'gen','dep'}
    stem = k{1};
    data = [data num2cell(T.([stem '_n_excluded' suffix]))]; %#ok<AGROW>
    cols{end+1} = [prefix upper(stem(1)) ' omitted']; %#ok<AGROW>
end
end

function v = local_parse_pos(str,default)
%Parse a positive scalar from an edit field; return default on empty/invalid.
%isreal guards complex literals like '3-4i': str2double parses them, isfinite
%is true for them, and x > 0 compares only the real part, so the accept
%condition passed. A complex n' then cleared every downstream check and errored
%in quantile (via prctile) instead of falling back to the default here.
v = default;
if isempty(str); return; end
x = str2double(str);
if isreal(x) && isfinite(x) && x > 0; v = x; end
end

function psyrat_svb(varargin)
%back button. takes user back to psyrat_start (same local-callback idiom as
%the sibling viewers -- each viewer file carries its own copy)

%close gui
close(varargin{3});

%go back to psyrat_start
psyrat_start;

end

function psyrat_view_loadnewfile(varargin)
%give user the chance to load a new file

%close gui
close(varargin{3});
psyrat_startview;

end

function local_gamma_difftrt_set_note(fig,summ,REL,default_note)
%Set the short on-screen note of a Gamma 15/16 result from the label the
%displayed summary carries (summ.gamma_difftrt_label, resolved at that
%summary's selection by psyrat_dynrel_summary). DEFAULT_NOTE, the
%estimand note, is shown unless the result's own analysis shows a
%validated label. Never throws.
try
    note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
    if isempty(note)
        return
    end
    screen = default_note;
    own = 'analysis15';
    if strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt')
        own = 'analysis16';
    end
    if isfield(summ,'gamma_difftrt_label') && isstruct(summ.gamma_difftrt_label)
        A = summ.gamma_difftrt_label.(own);
        %Code review of the solfix2 diff, M1: the validated wording only
        %while the resolver says the label may still be printed for REL as
        %REL and the installed code are now (one question for this refresh;
        %asked only when there is a validated label to print)
        if strcmp(A.status,'validated_label') && any(strcmp(A.label,{'supported','experimental'})) && ...
                local_gamma_difftrt_label_current(summ.gamma_difftrt_label,REL)
            %Unit 10c round 2 (ruling 2a): the general clause follows every
            %validated label, without a count (psyrat_gamma_difftrt_lines)
            %Pre-freeze review, C8: the tested-region notice follows, in the
            %words of psyrat_gamma_difftrt_lines ('region_notice'), as on
            %every other carrier. Built on a copy: a notice that cannot be
            %read leaves the estimand note, never a validated label
            %without its notice. Nothing is added inside the region.
            try
                validated = sprintf('%s%s Gamma difference model: %s %s',upper(A.label(1)), ...
                    A.label(2:end),A.text,psyrat_gamma_difftrt_lines('general_clause'));
                notes = psyrat_gamma_difftrt_lines('region_notice',A);
                for k = 1:numel(notes)
                    validated = [validated ' ' notes{k}]; %#ok<AGROW>
                end
                screen = validated;
            catch
                screen = default_note;
            end
        end
    end
    set(note,'String',screen,'TooltipString',screen);
catch
    %keep the note as it is
end
end

function d = local_check_digest(check)
%Review of f807153, minor 6: the installed summary digest a stored-record
%check obtained ('' when it has none, for example a failed check).
d = '';
if isstruct(check) && isscalar(check) && isfield(check,'summary_digest') && ...
        ischar(check.summary_digest)
    d = check.summary_digest;
end
end

function tf = local_gamma_difftrt_label_current(L,REL)
%Code review of the solfix2 diff, M1. Whether the label struct L may be
%printed for REL as REL and the installed code are now: the resolver's
%service psyrat_gamma_difftrt_qualification('label_current',L,REL), which
%never throws and hashes nothing for a label that shows no validated label.
%A label in which no analysis shows a validated label is not asked about
%(true: there is nothing to withdraw). Anything but an explicit true, an
%error included, is false: the carrier then omits the unverified label.
%Copies of this rule: psyrat_report.m and psyrat_dynrelplot.m.
tf = true;
try
    validated = false;
    for an = {'analysis15','analysis16'}
        if isstruct(L) && isscalar(L) && isfield(L,an{1}) && isstruct(L.(an{1})) && ...
                isfield(L.(an{1}),'status') && strcmp(L.(an{1}).status,'validated_label')
            validated = true;
        end
    end
    if ~validated
        return
    end
    tf = isequal(psyrat_gamma_difftrt_qualification('label_current',L,REL),true);
catch
    tf = false;
end
end

function opts = local_gamma_difftrt_gi_opts(gi,opts)
%Unit 9b, round 4: the resolver option gate_inputs only when this window's
%gate-input record exists (a struct). After a failed setup it is [], and
%passing it would make the resolver refuse the option (bad_option:
%gate_inputs): the resolver would withhold labels and rebuild on every click.
%Without it the resolver computes the digest itself. Second review of
%999267d, finding 3: the label form of the resolver accepts this option and
%ignores it (it computes the record from REL); only 'stored_record_check'
%uses it.
if isstruct(gi) && isscalar(gi)
    opts.gate_inputs = gi;
end
end

function [fresh,check] = local_gamma_difftrt_fresh(REL,base,check0,gi)
%Unit 9b (external review u09, finding 8): whether a cached summary may be
%shown again. The stored-record check is computed afresh (CHECK, returned
%for the qualification line) and must equal the one in use (CHECK0); the
%resolver, asked again as the summary asked it (the selection it resolved,
%gate evaluation off), must return the label the cache was built with
%(BASE). One comparison for both, so that the note and the qualification
%line cannot disagree. Never throws; an error counts as not fresh, which
%costs only a rebuild.
fresh = true;
check = check0;
try
    check = psyrat_gamma_difftrt_qualification('stored_record_check',REL, ...
        local_gamma_difftrt_gi_opts(gi,struct()));
    if ~isequaln(check,check0)
        fresh = false;
    end
    if isstruct(base) && isscalar(base) && isfield(base,'selection') && ...
            isstruct(base.selection)
        cur = psyrat_gamma_difftrt_qualification(REL,base.selection, ...
            local_gamma_difftrt_gi_opts(gi,struct('allow_gate',false)));
        if ~isequaln(cur,base)
            fresh = false;
        end
    end
catch
    fresh = false;
end
end

function [line,lines] = local_gamma_difftrt_eval_words(L,own,REL,sel) %#ok<INUSL>
%Unit 9b (finding 4), worded by unit 10c: the words of a gate evaluated on
%request at the displayed selection come from psyrat_gamma_difftrt_gate_lines
%('evaluated': the fresh gate record L.gate_record, with marked means and the
%frozen-stretch criterion, said to be evaluated at view time for this
%selection and not stored with the result). The table marks, the estimand
%note and the plot caption read the same record through the label on the
%cached summary (applyGateEvaluation). OWN is kept for the call's form.
Q = psyrat_gamma_difftrt_gate_lines('evaluated',REL,L,sel,'view');
line = Q.viewer;
lines = Q.lines;
end

function ok = local_gamma_difftrt_set_qual(fig,REL,sel,check)
%Unit 10b: refresh the fit-qualification line of a Gamma 15/16 viewer for
%the selection SEL a summary now displays (psyrat_gamma_difftrt_gate_lines
%reads the stored records; no gate is evaluated). Never throws. On a
%failure the line does NOT keep its previous text (round 3): it says that the
%qualification display failed, with the error identifier, and reads as
%unavailable; one console line names the identifier. OK is false after such
%a failure (unit 10c: the marks then add no second line).
ok = true;
note = findobj(fig,'Tag','psyrat_dynrel_qualification_note');
if isempty(note)
    return
end
try
    G = psyrat_gamma_difftrt_gate_lines(REL,sel,check);
    set(note,'String',G.viewer,'Tooltip',G.viewer);
catch err
    ok = false;
    msg = local_gamma_difftrt_qual_failed(err);
    set(note,'String',msg,'Tooltip',msg);
end
end

function msg = local_gamma_difftrt_qual_failed(err)
%Unit 10b, round 3: the words of a failed qualification display, and one
%console line with the error identifier (no silent catch).
id = err.identifier;
if isempty(id)
    id = 'unidentified';
end
msg = sprintf(['Fit qualification: assessment unavailable; the qualification display ' ...
    'failed (%s).'],id);
fprintf('Gamma 15/16 viewer: the fit-qualification display failed (%s).\n',id);
end

function labels = local_stratum_labels(REL)
%Unit 10b: the stratum labels of the result as text, one per fitted stratum
%(REL.out.labels); {'1'} when they cannot be read.
labels = {'1'};
try
    v = REL.out.labels;
    if iscell(v) && ~isempty(v)
        labels = cellfun(@(x) char(string(x)),reshape(v,1,[]),'UniformOutput',false);
    end
catch
    labels = {'1'};
end
end

function s = local_sensitivity_stratum(f)
%Unit 10b: the stratum the prior-sensitivity window shows (its selector's
%value; 1 when the result has one stratum and the window has no selector).
s = 1;
pop = findobj(f,'Tag','psyrat_dynrel_sensitivity_stratum');
if ~isempty(pop)
    s = get(pop,'Value');
end
end

function lines = local_ssrho_sentences(lines)
%Gamma analysis 21: the lines of psyrat_gamma_ssrho_lines carry no closing
%period, because the report joins them with ' | ' and the exports print one
%per header row. A window note runs them together as prose, so each line
%that does not already end a sentence gets a closing period.
for k = 1:numel(lines)
    if isempty(regexp(lines{k},'[.?!]\s*$','once'))
        lines{k} = [lines{k} '.'];
    end
end
end

function txt = local_coefficient_line(summ)
%The test-retest coefficient and its number of occasions, for the note of the
%participant table (G187).
nocc = arrayfun(@(st) st.nocc,summ.strata(~arrayfun(@(st) isempty(st.nocc),summ.strata)));
txt = ['Reliability coefficient: ' summ.coefficient];
if isscalar(unique(nocc))
    txt = sprintf('%s, occasions n'' = %g.',txt,nocc(1));
elseif ~isempty(nocc)
    txt = sprintf('%s, occasions n'' by stratum = %s.',txt,strjoin(compose('%g',nocc(:)'),', '));
end
end
