function inctrltable = psyrat_depcutofft(varargin)
%Display a table with the information for the cutoffs stratified by group
% and condition
%
%psyrat_depcutofft('psyrat_data',psyrat_data,'gui',1);
%
%
%Inputs
% psyrat_data - PsyRAT data structure array.
% gui - 0 for off, 1 for on
%
%Outputs
% inctrltable - table displaying the trial cutoff information
% a gui will also be shown if desired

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

if ~isempty(varargin)
    
    %the optional inputs check assumes that there was an even number of
    %optional inputs entered. If not, an error will displayed and the
    %script will terminate.
    if mod(length(varargin),2)
        error('varargin:incomplete',... %Error code and associated error
            strcat('WARNING: Inputs are incomplete \n\n',...
            'Make sure each variable input is paired with a value \n',...
            'See help psyrat_dep for more information about inputs'));
    end
    
    %check if psyrat_data was specified.
    %If it is not found, set display error.
    ind = find(strcmpi('psyrat_data',varargin),1);
    if ~isempty(ind)
        psyrat_data = varargin{ind+1};
    else
        error('varargin:psyrat_data',... %Error code and associated error
            strcat('WARNING: psyrat_data not specified \n\n',...
            'Please input psyrat_data (PsyRAT data structure array).\n',...
            'See help psyrat_depvtrialsplot for more information \n'));
    end
    
    %check if gui was specified
    %If it is not found, set display error.
    ind = find(strcmpi('gui',varargin),1);
    if ~isempty(ind)
        gui = varargin{ind+1};
    else
        error('varargin:gui',... %Error code and associated error
            strcat('WARNING: gui not specified \n\n',...
            'Please input gui specifying whether to display a gui.\n',...
            '0 for off, 1 for on\n',...
            'See help psyrat_depvtrialsplot for more information \n'));
    end
    
end

%check whether any groups exist
if strcmpi(psyrat_data.rel.groups,'none')
    ngroups = 1;
    %gnames = cellstr(psyrat_data.rel.groups);
    gnames ={''};
else
    ngroups = length(psyrat_data.rel.groups);
    gnames = psyrat_data.rel.groups(:);
end

%check whether any events exist
if strcmpi(psyrat_data.rel.events,'none')
    nevents = 1;
    %enames = cellstr(psyrat_data.rel.events);
    enames = {''};
else
    nevents = length(psyrat_data.rel.events);
    enames = psyrat_data.rel.events(:);
end

%figure out whether groups or events need to be considered
%1 - no groups or event types to consider
%2 - possible multiple groups but no event types to consider
%3 - possible event types but no groups to consider
%4 - possible groups and event types to consider

if ngroups == 1 && nevents == 1
    analysis = 1;
elseif ngroups > 1 && nevents == 1
    analysis = 2;
elseif ngroups == 1 && nevents > 1
    analysis = 3;
elseif ngroups > 1 && nevents > 1
    analysis = 4;
end

%create placeholders for displaying data in tables in guis
label = {};
trlcutoff = {};
dep = {};

if isfield(psyrat_data,'relsummary') && isfield(psyrat_data.relsummary,'gcoeff_name') && ...
        strcmpi(psyrat_data.relsummary.gcoeff_name,'gen')
    rel_name = 'Generalizability';
else
    rel_name = 'Dependability';
end
[pair_label,~,event_label,event_problem] = psyrat_gaussian9_pair_label(psyrat_data);
if ~isempty(event_label)
    rel_name = event_label;
end

%put data together to display in tables
for gloc=1:ngroups
    for eloc=1:nevents
        
        %label for group and/or event
        switch analysis
            case 1
                label{end+1} = 'Measurement';
            case 2
                label{end+1} = gnames{gloc};
            case 3
                label{end+1} = enames{eloc};
            case 4
                label{end+1} = [gnames{gloc} ' - ' enames{eloc}];
        end
        
        %pull the trial cutoff
        trlcutoff{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlcutoff;
        
        %create a string with the dependability point estimate and credible
        %interval for cutoff data
        if isempty(event_problem)
            %Test-retest difference scores (trt_diff) keep the coefficient at
            %the cutoff in relcutoff; their rel is at the mean or median
            %observed trial count. The other summaries that reach this table
            %have no relcutoff and keep this row's value in rel (for
            %subject-level differences it is at a mean trial count, G60).
            ev = psyrat_data.relsummary.group(gloc).event(eloc);
            if isfield(ev,'relcutoff')
                coef = ev.relcutoff;
            else
                coef = ev.rel;
            end
            dep{end+1} = sprintf(' %0.2f CI [%0.2f %0.2f]',coef.m,coef.ll,coef.ul);
        else
            dep{end+1} = event_problem;
        end
        if isfield(psyrat_data.relsummary.group(gloc).event(eloc),'cutoff_extrapolated') && ...
                psyrat_data.relsummary.group(gloc).event(eloc).cutoff_extrapolated
            dep{end} = [dep{end} ' (projection beyond observed data)'];
        end
        
    end
    
    if any(strcmp(psyrat_data.rel.analysis,{'ic_diff','ic_diff_sserrvar','trt_diff'}))

        switch analysis
            case 3
                label{end+1} = 'diff score';
            case 4
                label{end+1} = [gnames{gloc} ' - diff score'];
        end
        %The one-facet difference score derives its own common trial count
        %(psyrat_diffrel_trlcutoff), so print it rather than suppressing it.
        %Analyses without such a count, and summaries saved before it existed,
        %have no ntrials field and keep the placeholder. For trt_diff the row is
        %evaluated at the two event cutoffs, or at the observed counts without them.
        diffcut = psyrat_data.relsummary.group(gloc).diffscore.trlcutoff;
        if isfield(diffcut,'ntrials')
            diffntrl = diffcut.ntrials;
            if ~isempty(event_label) && ...
                    ~(isnumeric(diffntrl) && isscalar(diffntrl) && isreal(diffntrl) && ...
                    isfinite(diffntrl) && (diffntrl == -1 || (diffntrl > 0 && diffntrl == fix(diffntrl))))
                diffntrl = '---';
            end
        else
            diffntrl = '---';
        end
        trlcutoff{end+1} = diffntrl;

        %create a string with the dependability point estimate and credible
        %interval for cutoff data
        status = psyrat_gaussian9_pair_status(psyrat_data,gloc,true);
        if isempty(status)
            status = sprintf(' %0.2f CI [%0.2f %0.2f]',diffcut.pt,diffcut.ll,diffcut.ul);
            if strcmp(event_label,'Reliability')
                status = [status ' (' pair_label ')'];
            end
            %G186: the difference score has its own coefficient choice
            if strcmp(psyrat_data.rel.analysis,'trt_diff') && ...
                    isfield(diffcut,'est_type') && ~strcmpi(diffcut.est_type,rel_name)
                status = [status ' (' diffcut.est_type ')'];
            end
        end
        dep{end+1} = status;
        if isfield(diffcut,'cutoff_extrapolated') && diffcut.cutoff_extrapolated
            dep{end} = [dep{end} ' (projection beyond observed data)'];
        end
    end
end

%analysis-unit label fragments (trial vs split). A parallel-splits run measures
%splits, so the cutoff is a number of splits; psyrat_unitlabels defaults to
%"trial" when no splits flag is present, so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

%create table to display the cutoff information with its associated
%dependability info
inctrltable = table(label',trlcutoff',dep');

inctrltable.Properties.VariableNames = {'Label',L.CutoffVar,...
    rel_name};

%only display gui if desired
if gui == 1
    
    %define parameters for figure size
    %Fixed cutoff width keeps trial/split headers whole; leave grid and
    %vertical-scrollbar slack beyond the three columns (G115).
    figwidth = 600;
    coefficient_width = 170;
    if any(contains(dep,'projection beyond observed data'))
        figwidth = 900;
        coefficient_width = 480;
    elseif any(contains(dep,'ability)'))   %a row names its own coefficient (G186)
        figwidth = 720;
        coefficient_width = 290;
    end
    figheight = 400;
    
    %define space between rows and first row location
    rowspace = 25;
    row = figheight - rowspace*1.6;
    
    %create a gui to display the cutoff information table
    psyrat_inctrl= psyrat_newfigure('unit','pix',...
        'position',[1150 700 figwidth figheight],...
        'menub','no',...
        'Tag','psyrat_output',...
        'name',...
        ['Results of Increasing the ' L.NumberOf ' on ' rel_name],...
        'numbertitle','off',...
        'resize','off');
    
    %Add table title
    uicontrol(psyrat_inctrl,'Style','text','fontsize',16,...
        'HorizontalAlignment','center',...
        'String',...
        sprintf('%s Analyses, %s Cutoff\n',rel_name,...
        psyrat_cutoff_text(psyrat_data.relsummary.depcutoff)),...
        'Position',[0 row figwidth 20]);
    
    uicontrol(psyrat_inctrl,'Style','text','fontsize',16,...
        'HorizontalAlignment','center',...
        'String',...
        sprintf('Cutoff Used the %s',...
        psyrat_cutoff_measure_label(psyrat_data)),...
        'Position',[0 row-20 figwidth 20]);
    
    %Start a table
    t = uitable('Parent',psyrat_inctrl,'Position',...
        [25 100 figwidth-50 figheight-175],...
        'Data',table2cell(inctrltable));
    set(t,'ColumnName',{'Label' L.Cutoff rel_name});
    set(t,'ColumnWidth',{200 120 coefficient_width});
    set(t,'RowName',[]);
    
    %Create a save button that will take save the table
    uicontrol(psyrat_inctrl,'Style','push','fontsize',14,...
        'HorizontalAlignment','center',...
        'String','Save Table',...
        'Position', [figwidth/8 25 figwidth/4 50],...
        'Callback',{@psyrat_saveinctrltable,psyrat_data,inctrltable});

    psyrat_d_occasion_figure_note(psyrat_inctrl, ...
        psyrat_d_summary_notice(psyrat_data,{'gcoeff','diffgcoeff'}));
    lbl = psyrat_trt_coeflabel(psyrat_data);   %empty for one session (G187)
    if ~isempty(lbl)
        psyrat_figure_top_note(psyrat_inctrl,lbl,'psyrat_trt_coefficient_note');
        movegui(psyrat_inctrl,'onscreen');
    end

    notes = psyrat_gaussian9_notes(psyrat_data.rel);
    if ~isempty(notes)
        psyrat_figure_top_note(psyrat_inctrl,strjoin(notes,' '),'psyrat_gaussian9_disclosure');
        movegui(psyrat_inctrl,'onscreen');
    end

end

end


function psyrat_saveinctrltable(varargin)
%if the user pressed the button to save the table with the information
%about the cutoffs

%parse inputs
psyrat_data = varargin{3};
incltrltable = varargin{4};

%analysis-unit label fragments (trial vs split) for the CSV header; defaults to
%"trial" so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

if isfield(psyrat_data,'relsummary') && isfield(psyrat_data.relsummary,'gcoeff_name') && ...
        strcmpi(psyrat_data.relsummary.gcoeff_name,'gen')
    rel_name = 'Generalizability';
else
    rel_name = 'Dependability';
end
[~,~,event_label] = psyrat_gaussian9_pair_label(psyrat_data);
if ~isempty(event_label)
    rel_name = event_label;
end

%ask the user where the file should be saved. XLSX now writes cross-platform
%via writecell/writetable, so both formats are offered on every platform
%(including macOS).
[savename, savepath] = uiputfile(...
    {'*.xlsx','Excel File (.xlsx)';'*.csv',...
    'Comma-Separated Value File (.csv)'},...
    'Where would you like to save table?');

%bail out if the user cancelled the save dialog (F3: every table Save site guards this
%the same way; psyrat_criterionfigures and psyrat_savesscoeffs were the precedents)
if isequal(savename,0) || isequal(savepath,0)
    return;
end

[~,~,ext] = fileparts(fullfile(savepath,savename));
dNotice = psyrat_d_summary_notice(psyrat_data,{'gcoeff','diffgcoeff'});

%save as either excel or csv file
if strcmpi(ext,'.xlsx')   %F3: case-insensitive like every sibling save site
    
    filehead = {'Table Generated on'; datestr(clock);''};
    filehead{end+1} = psyrat_versionline(psyrat_data);
    filehead{end+1} = '';
    filehead{end+1} = sprintf('Dataset: %s',psyrat_data.rel.filename);
    filehead{end+1} = sprintf('%s Cutoff: %0.4f',...
        rel_name,...
        psyrat_data.relsummary.depcutoff);
    filehead{end+1} = sprintf('Cutoff Threshold used the %s',...
        psyrat_cutoff_measure_label(psyrat_data));
    filehead{end+1} = psyrat_iterline(psyrat_data.rel);
    %run provenance (seed/engine/priors/convergence); fail-open
    filehead = [filehead; psyrat_provenance_lines(psyrat_data)];
    if ~isempty(dNotice)
        filehead{end+1} = dNotice;
    end
    filehead{end+1}='';
    filehead{end+1}='';

    %the same header and table rows into a fresh workbook, checked cell by cell
    %before it replaces the chosen file (G110)
    psyrat_replace_workbook(fullfile(savepath,savename),filehead,incltrltable,...
        length(filehead));
    
elseif strcmpi(ext,'.csv')
    
    fid = psyrat_open_csv(fullfile(savepath,savename));
    fprintf(fid,'%s\n','Table Generated on');
    fprintf(fid,'%s\n',datestr(clock));
    fprintf(fid,'%s\n',psyrat_versionline(psyrat_data));
    fprintf(fid,' \n');
    %quote the runtime-content header lines per the CSV convention (B19,
    %psyrat_quote_csv_header): the filename and threshold text can carry
    %commas and the Chains line always does; comma-free lines stay
    %byte-identical, and the Chains payload keeps its historical trailing
    %space inside the quotes
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        sprintf('Dataset: %s',psyrat_data.rel.filename)));
    fprintf(fid,'%s Cutoff: %0.4f\n',rel_name,...
        psyrat_data.relsummary.depcutoff);
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        sprintf('Cutoff Threshold used the %s',...
        psyrat_cutoff_measure_label(psyrat_data))));
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        psyrat_iterline(psyrat_data.rel)));
    psyrat_fprintf_provenance(fid, psyrat_data);
    if ~isempty(dNotice)
        fprintf(fid,'%s\n',psyrat_quote_csv_header(dNotice));
    end
    fprintf(fid,' \n');

    fprintf(fid,'%s', strcat('Label,',L.Cutoff,',',rel_name));
    fprintf(fid,' \n');
    
    for i = 1:height(incltrltable)
        %The cutoff column is deliberately mixed: a numeric count for analyses
        %that derive one, and a character placeholder for those that do not.
        %Printing it with %d fed the placeholder's character codes to a numeric
        %conversion, which then recycled the format string and split the row
        %across two lines with every field shifted. Convert to text first and
        %print with %s. num2str of an integer double emits the same digits %d
        %did, so all-numeric output is unchanged.
        cutval = incltrltable{i,2};
        cutval = cutval{1};
        if ~ischar(cutval)
            cutval = num2str(cutval);
        end

        formatspec = '%s,%s,%s\n';
        fprintf(fid,formatspec,char(incltrltable{i,1}),...
            cutval,char(incltrltable{i,3}));
    end
    
    fclose(fid);
    
else

    %F3: a name that ends in neither .xlsx nor .csv (a typed extension the
    %dialog's filter did not supply) used to fall through this chain silently,
    %so nothing was written and nothing said so.
    errordlg({sprintf('The file name "%s" does not end in .xlsx or .csv; nothing was saved.',savename);...
        'How to fix: choose the Excel or CSV file type in the save dialog, or type a name ending in .xlsx or .csv, then save again.'},...
        'Unsupported File Type','modal');

end


end
