function overalltable = psyrat_trt_reloverallt(varargin)
%Display a table with the overall reliability information for data after
% applying the cutoff
%
%psyrat_trt_reloverallt('psyrat_data',psyrat_data,'gui',1);
%
%
%Inputs
% psyrat_data - PsyRAT data structure array.
% gui - 0 for off, 1 for on
%
%Outputs
% overalltable - table displaying reliability information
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
overallrel = {};
mintrl = {};
maxtrl = {};
meantrl = {};
medtrl = {};
stdtrl = {};
goodn = {};
badn = {};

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
        
        %create a string with the reliability point estimate and credible
        %interval for overall data
        overallrel{end+1} = sprintf(' %0.2f CI [%0.2f %0.2f]',...
            psyrat_data.relsummary.group(gloc).event(eloc).rel.m,...
            psyrat_data.relsummary.group(gloc).event(eloc).rel.ll,...
            psyrat_data.relsummary.group(gloc).event(eloc).rel.ul);
        
        %put together trial summary information
        mintrl{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlinfo.min;
        maxtrl{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlinfo.max;
        meantrl{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlinfo.mean;
        medtrl{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlinfo.med;
        stdtrl{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).trlinfo.std;
        
        %pull good and bad ns
        goodn{end+1} = psyrat_data.relsummary.group(gloc).event(eloc).goodn;
        badn{end+1} = length(psyrat_data.relsummary.group(gloc).badids);
            %G44/G84: there is no retained-population summary at n Included 0.
            %Keep the raw reference and its population provenance in relsummary.
            if isempty(psyrat_data.relsummary.group(gloc).goodids)
                overallrel{end} = '---';
                mintrl{end} = '---'; maxtrl{end} = '---';
                meantrl{end} = '---'; medtrl{end} = '---'; stdtrl{end} = '---';
            elseif isfield(psyrat_data.relsummary.group(gloc).event(eloc),'summary_population') && ...
                    strcmp(psyrat_data.relsummary.group(gloc).event(eloc).summary_population,'full_sample_reference')
                overallrel{end} = [overallrel{end} ' (full-sample reference)'];
            end
        
    end
end


%create table to describe the data including all trials
overalltable = table(label',goodn',badn',overallrel',meantrl',...
    medtrl',stdtrl',mintrl',maxtrl');

switch psyrat_data.relsummary.gcoeff_name
    case 'dep'
        rel_name = 'Dependability';
    case 'gen'
        rel_name = 'Generalizability';
end

%analysis-unit label fragments (trial vs split); a parallel-splits run reports
%splits, not trials. psyrat_unitlabels defaults to "trial" when no splits flag is
%present, so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

overalltable.Properties.VariableNames = {'Label', ...
    'n_Included','n_Excluded', ...
    rel_name, ['Mean_Num_' L.Units], ['Med_Num_' L.Units],...
    ['Std_Num_' L.Units],['Min_Num_' L.Units],...
    ['Max_Num_' L.Units]};

%display gui if desired
if gui == 1
    
    %define parameters for figure size
    %G98: a fixed Label width and the room for it (see psyrat_depoverallt)
    %F5: every column has a width and the window holds the widths plus the
    %margins, 20 px of grid slack and a scrollbar (see psyrat_depoverallt)
    %G104: 90 px n columns (1035 / 1215 px of columns), capped at the display
    coefwidth = 170;
    if any(contains(overallrel,'full-sample reference'))
        coefwidth = 350;
    elseif any(contains(overallrel,'ability)'))   %a row names its own coefficient (G186)
        coefwidth = 290;
    end
    figwidth = 960 + coefwidth;
    figwidth = psyrat_fitfigwidth(figwidth);   %G104: capped at the display width (the table scrolls when capped)
    figheight = 500;
    
    %define space between rows and first row location
    rowspace = 25;
    row = figheight - rowspace*2;
    
    %occasion-estimand label distinguishing single-occasion (n'_o = 1) from a
    %multi-occasion composite (n'_o = k) test-retest score (audit sec.14)
    occlabel = psyrat_trt_occlabel(psyrat_data);

    %create a gui for displaying the overall trial information
    psyrat_overall= psyrat_newfigure('unit','pix',...
        'position',[1150 150 figwidth figheight],...
        'menub','no',...
        'Tag','psyrat_output',...
        'name',[rel_name ' Analyses Including All ' L.Units ' - ' occlabel],...
        'numbertitle','off',...
        'resize','off');

    %Start a table
    t = uitable('Parent',psyrat_overall,'Position',...
        [25 100 figwidth-50 figheight-175],...
        'Data',table2cell(overalltable));
    set(t,'ColumnName',psyrat_uitable_headers({'Label' 'n Included' 'n Excluded' ...
        rel_name ['Mean ' L.NumSymbol] ['Med ' L.NumSymbol]...
        ['Std Dev of ' L.Units] ['Min ' L.NumSymbol] ['Max ' L.NumSymbol]}));   %G104: two-line headers on screen
    set(t,'ColumnWidth',{150 90 90 coefwidth 110 110 115 100 100});
    set(t,'RowName',[]);
    figwidth = psyrat_fit_uitable(t, figwidth, 18);
    movegui(psyrat_overall,'onscreen');   %G104: slide the window inside the display, never off it

    %Print the name of the loaded dataset
    uicontrol(psyrat_overall,'Style','text','fontsize',16,...
        'HorizontalAlignment','center',...
        'String',sprintf('Overall %s',rel_name),...
        'Position',[0 row figwidth 25]);
    
    %Create a save button that will take save the table
    uicontrol(psyrat_overall,'Style','push','fontsize',14,...
        'HorizontalAlignment','center',...
        'String','Save Table',...
        'Position', [.5*figwidth/8 25 figwidth/4 50],...
        'Callback',{@psyrat_saveoveralltable,psyrat_data,overalltable});
    
    %Create button that will save good/bad ids
    uicontrol(psyrat_overall,'Style','push','fontsize',14,...
        'HorizontalAlignment','center',...
        'String','Save IDs',...
        'Position', [3*figwidth/8 25 figwidth/4 50],...
        'Callback',{@psyrat_saveids,psyrat_data});
    
    str = sprintf(['Use this button to estimate the reliability coefficient\n'...
        'for a given ' L.numberof '. This is helpful when adequate reliability\n'...
        'is not reached but you want to estimate obtained reliability']);
    
    
    if any(strcmp(psyrat_data.relsummary.reltype_name,{'trt','ic_trt'}))
        %Create button that estimates a new reliability coefficient for the
        %current TRT reliability configuration.
        uicontrol(psyrat_overall,'Style','push','fontsize',14,...
            'HorizontalAlignment','center',...
            'String',{'Estimate New';'Reliability Coefficient'},...
            'Tooltip', str,...
            'Position', [5.5*figwidth/8 25 figwidth/4 50],...
            'Callback',{@psyrat_newrel,psyrat_data});
        
    end

    psyrat_d_occasion_figure_note(psyrat_overall, ...
        psyrat_d_summary_notice(psyrat_data,'gcoeff'));
    %which coefficient, error type and number of occasions (G187)
    psyrat_figure_top_note(psyrat_overall,psyrat_trt_coeflabel(psyrat_data),'psyrat_trt_coefficient_note');
    movegui(psyrat_overall,'onscreen');

end

end



function psyrat_saveoveralltable(varargin)
%if the button to save the overall trial information table was pressed

%parse inputs
psyrat_data = varargin{3};
overalltable = varargin{4};

%analysis-unit label fragments (trial vs split) for the CSV header; defaults to
%"trial" so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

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
dNotice = psyrat_d_summary_notice(psyrat_data,'gcoeff');

switch psyrat_data.relsummary.gcoeff_name
    case 'dep'
        rel_name = 'Dependability';
    case 'gen'
        rel_name = 'Generalizability';
end

%occasion-estimand label distinguishing single-occasion (n'_o = 1) from a
%multi-occasion composite (n'_o = k) test-retest score (audit sec.14)
occlabel = psyrat_trt_occlabel(psyrat_data);

%save either an excel or csv file
if strcmpi(ext,'.xlsx')   %F3: case-insensitive like every sibling save site

    %print header information about the dataset
    %Use the resolved coefficient name: rel_name is already 'Generalizability' on a
    %gcoeff=2 run, and hard-coding "Dependability" here made line 1 of the export
    %contradict both the cutoff line and the coefficient column inside the same file.
    filehead = {[rel_name ' Table Generated on']; datestr(clock);''};
    filehead{end+1} = psyrat_versionline(psyrat_data);
    filehead{end+1} = occlabel;
    filehead{end+1} = '';
    filehead{end+1} = sprintf('Dataset: %s',psyrat_data.rel.filename);
    filehead{end+1} = sprintf('%s Cutoff: %0.4f',...
        rel_name,...
        psyrat_data.relsummary.relcutoff);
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

    %write table: the same header and table rows into a fresh workbook, checked
    %cell by cell before it replaces the chosen file (G110; writing into an
    %existing workbook kept its old rows and sheets)
    psyrat_replace_workbook(fullfile(savepath,savename),filehead,overalltable,...
        length(filehead));
    
elseif strcmpi(ext,'.csv')
    
    %print header information about dataset
    fid = psyrat_open_csv(fullfile(savepath,savename));
    fprintf(fid,'%s',[rel_name ' Table Generated on ']);
    fprintf(fid,'%s\n',datestr(clock));
    fprintf(fid,'%s\n',psyrat_versionline(psyrat_data));
    fprintf(fid,'%s\n',psyrat_quote_csv_header(occlabel));
    fprintf(fid,' \n');
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        sprintf('Dataset: %s',psyrat_data.rel.filename)));
    fprintf(fid,'%s Cutoff: %0.4f\n',...
        rel_name,...
        psyrat_data.relsummary.relcutoff);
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

    %'%s' (was '%s%s%s'): the bracket concatenation builds ONE char array,
    %so two of the three conversions had no data and printed nothing --
    %harmless by MATLAB's argument-exhaustion, but the depoverallt twin
    %uses the correct single conversion (adversarial wave, 2026-08-29)
    fprintf(fid,'%s', ['Label,N Included,N Excluded,'...
        rel_name...
        ',Mean Num of ' L.Units ',Med Num of ' L.Units ','...
        'Std Dev Num of ' L.Units ',Min Num of ' L.Units...
        ',Max Num of ' L.Units]);
    fprintf(fid,' \n');
    
    %write the table information.
    %G47 (latent hardening): unlike the depoverallt twin of this loop, no
    %reachable route feeds this writer a '---' cell today -- trt_diff
    %overall tables go through psyrat_depoverallt (psyrat_relfigures /
    %psyrat_report both route them there), and this builder has no dash
    %block -- but the loop was byte-for-byte the same trap: a char cell
    %pushed through %d prints each character's numeric code and recycles
    %the format, garbling one row across multiple lines. Same fix as
    %there: render every cell to a string first (numeric cells through the
    %exact former numeric conversions, so all current rows stay
    %byte-identical), then join and write the row through ONE %s conversion
    %-- a single pre-joined line cannot lose fields to fprintf's
    %argument-flattening, which an empty char cell would otherwise trigger.
    %Column 6 (median trial count) prints with %g, not %d: a half-integer
    %median (an even trial count) rendered as %e under %d (the one-facet
    %writer's P4 observation, 2026-09-04, applies here identically). %g
    %prints an integer median exactly as %d did.
    numspec = {'%s','%d','%d','%s','%0.2f','%g','%0.2f','%d','%d'};
    for i = 1:height(overalltable)
        rowstr = cell(1,9);
        for j = 1:9
            val = overalltable{i,j};
            if iscell(val); val = val{1}; end
            if ischar(val)
                %Label and coefficient strings, plus any '---' placeholder
                rowstr{j} = val;
            else
                rowstr{j} = sprintf(numspec{j},val);
            end
        end
        fprintf(fid,'%s\n',strjoin(rowstr,','));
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

function psyrat_saveids(varargin)
%if the user pressed the button to save which ids were considered good and
%which were considered bad (based on whether data met the cutoff thresholds

psyrat_data = varargin{3};

%ask the user where the file should be saved. XLSX now writes cross-platform
%via writecell, so both formats are offered on every platform (including macOS).
[savename, savepath] = uiputfile(...
    {'*.xlsx','Excel File (.xlsx)';'*.csv',...
    'Comma-Separated Value File (.csv)'},...
    'Where would you like to save the data?');

%bail out if the user cancelled the save dialog (F3: every table Save site guards this
%the same way; psyrat_criterionfigures and psyrat_savesscoeffs were the precedents)
if isequal(savename,0) || isequal(savepath,0)
    return;
end

[~,~,ext] = fileparts(fullfile(savepath,savename));
dNotice = psyrat_d_summary_notice(psyrat_data,'gcoeff');

switch psyrat_data.relsummary.gcoeff_name
    case 'dep'
        rel_name = 'Dependability';
    case 'gen'
        rel_name = 'Generalizability';
end

%save the information in either an excel or csv format
if strcmpi(ext,'.xlsx')   %F3: case-insensitive like every sibling save site
    
    datap{1,1} = 'Data Generated on';
    datap{end+1,1} = datestr(clock);
    datap{end+1,1} = psyrat_versionline(psyrat_data);
    datap{end+1,1} = '';
    datap{end+1,1} = sprintf('Dataset: %s',psyrat_data.rel.filename);
    datap{end+1,1} = sprintf('%s Cutoff: %0.4f',...
        rel_name,...
        psyrat_data.relsummary.relcutoff);
    datap{end+1,1} = sprintf('Cutoff Threshold used the %s',...
        psyrat_cutoff_measure_label(psyrat_data));
    datap{end+1,1} = psyrat_iterline(psyrat_data.rel);
    datap = [datap; psyrat_provenance_lines(psyrat_data)];
    if ~isempty(dNotice)
        datap{end+1,1} = dNotice;
    end
    datap{end+1,1}='';
    datap{end+1,1}='';
    datap{end+1,1} = 'Good IDs'; datap{end,2} = 'Bad IDs';
    datap{end,3} = 'Good Group'; datap{end,4} = 'Bad Group';
    
    gids = [];
    bids = [];
    ggroups = cell(0,1); bgroups = cell(0,1);
    srow = length(datap);
    
    for j=1:length(psyrat_data.relsummary.group)
        gids = [gids;psyrat_data.relsummary.group(j).goodids(:)];
        bids = [bids;psyrat_data.relsummary.group(j).badids(:)];
        groupname = psyrat_data.relsummary.group(j).name;
        if isempty(groupname); groupname = 'none'; end
        ggroups = [ggroups;repmat({groupname},numel(psyrat_data.relsummary.group(j).goodids),1)];
        bgroups = [bgroups;repmat({groupname},numel(psyrat_data.relsummary.group(j).badids),1)];
    end
    
    for i = 1:length(gids)
        datap{i+srow,1}=char(gids(i));
        datap{i+srow,3}=ggroups{i};
    end
    
    for i = 1:length(bids)
        datap{i+srow,2}=char(bids(i));
        datap{i+srow,4}=bgroups{i};
    end
    
    %a fresh, checked workbook replaces the chosen file (G110)
    psyrat_replace_workbook(fullfile(savepath,savename),datap);
    
elseif strcmpi(ext,'.csv')
    
    fid = psyrat_open_csv(fullfile(savepath,savename));
    fprintf(fid,'%s\n','Data Generated on');
    fprintf(fid,'%s\n',datestr(clock));
    fprintf(fid,'%s\n',psyrat_versionline(psyrat_data));
    fprintf(fid,' \n');
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        sprintf('Dataset: %s',psyrat_data.rel.filename)));
    fprintf(fid,'%s Cutoff: %0.4f\n',...
        rel_name,...
        psyrat_data.relsummary.relcutoff);
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        sprintf('Cutoff Threshold used the %s',...
        psyrat_cutoff_measure_label(psyrat_data))));
    fprintf(fid,'%s\n',psyrat_quote_csv_header(...
        psyrat_iterline(psyrat_data.rel)));
    psyrat_fprintf_provenance(fid,psyrat_data);
    if ~isempty(dNotice)
        fprintf(fid,'%s\n',psyrat_quote_csv_header(dNotice));
    end
    fprintf(fid,' \n');
    fprintf(fid,'%s\n','Good IDs,Bad IDs,Good Group,Bad Group');
    
    gids = [];
    bids = [];
    ggroups = cell(0,1); bgroups = cell(0,1);
    
    for j=1:length(psyrat_data.relsummary.group)
        gids = [gids;psyrat_data.relsummary.group(j).goodids(:)];
        bids = [bids;psyrat_data.relsummary.group(j).badids(:)];
        groupname = psyrat_data.relsummary.group(j).name;
        if isempty(groupname); groupname = 'none'; end
        ggroups = [ggroups;repmat({groupname},numel(psyrat_data.relsummary.group(j).goodids),1)];
        bgroups = [bgroups;repmat({groupname},numel(psyrat_data.relsummary.group(j).badids),1)];
    end
    
    maxlength = max([length(gids) length(bids)]);
    for i = 1:maxlength
        fields = {'','','',''};
        if i <= length(gids); fields([1 3]) = {gids{i},ggroups{i}}; end
        if i <= length(bids); fields([2 4]) = {bids{i},bgroups{i}}; end
        fields = cellfun(@local_id_csv_field,fields,'UniformOutput',false);
        fprintf(fid,'%s\n',strjoin(fields,','));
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



function psyrat_newrel(varargin)
%if the user pressed the button to calculate a new test-retest reliability
%coefficient, this gui will be pulled up

psyrat_data = varargin{3};

%analysis-unit label fragments (trial vs split) for the recalculation prompts;
%defaults to "trial" so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

%define parameters for figure position
figwidth = 550;
figheight = 250;

%define space between rows and first row location
rowspace = 40;
row = figheight - rowspace*2;

%define locations of column 1 and 2
lcol = 30;
rcol = (figwidth/8)*5;

%specify font size
fsize = 14;

%create the gui
psyrat_newrelgui = psyrat_newfigure('unit','pix',...
    'position',[400 400 figwidth figheight],...
    'menub','no',...
    'Tag','psyrat_output',...
    'name','Specify Inputs',...
    'numbertitle','off',...
    'resize','off');

%Print the name of the loaded dataset
uicontrol(psyrat_newrelgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','center',...
    'String',['Dataset:  ' psyrat_data.rel.filename],...
    'Tooltip','Dataset that was used',...
    'Position',[0 row figwidth 25]);

%next row
row = row - (rowspace*.45);

%Print the name of the measurement analyzed
uicontrol(psyrat_newrelgui,'Style','text','fontsize',fsize,...
    'HorizontalAlignment','center',...
    'String',['Measurement:  ' psyrat_data.proc.measheader],...
    'Tooltip','Measurement that was analyzed',...
    'Position',[0 row figwidth 25]);

%next row
row = row - (rowspace*1.4);

str = sprintf(['Number of ' L.units ' to use for recalculating reliability\n',...
    'This should be the mean or median ' L.numberof ' retained for averaging']);

%Print the text for reliability cutoff with a box for the user to specify
%the input
uicontrol(psyrat_newrelgui,...
    'Style','text',...
    'fontsize',fsize,...
    'HorizontalAlignment','left',...
    'String',[L.NumberOf ':'],...
    'Tooltip',str,...
    'Position', [lcol row figwidth/4 25]);

inputs.trls = uicontrol(psyrat_newrelgui,...
    'Style','edit',...
    'fontsize',fsize,...
    'String','',...
    'Position', [rcol+5 row+6 figwidth/4 25]);

%next row
row = row - rowspace*2;

str = sprintf(['Use this button to estimate the new test-retest reliability\n'...
    'information for the specified ' L.numberof '.']);

%Create button that will save good/bad ids
uicontrol(psyrat_newrelgui,'Style','push','fontsize',14,...
    'HorizontalAlignment','center',...
    'String',{'Estimate New';'Reliability Coefficient'},...
    'Tooltip', str,...
    'Position', [.5*figwidth/8 row figwidth/1.11 50],...
    'Callback',{@psyrat_shownewrel,psyrat_data,inputs.trls});

end

function psyrat_shownewrel(varargin)
%estimate the new reliability estimates and show it

psyrat_data = varargin{3};

%analysis-unit label fragments (trial vs split) for the recalculated table;
%defaults to "trial" so non-splits output is byte-identical.
usplit = 1;
if isfield(psyrat_data.rel,'splits'); usplit = psyrat_data.rel.splits; end
L = psyrat_unitlabels(usplit);

%COMPLEX-LITERAL GUARD, and the field's first validation of any kind.
%
%ntrls is n', the size of the composite the D-study projects to, and it reaches
%psyrat_rel_trt as 'obs', where it DIVIDES the error term in all six
%gcoeff x reltype formulas. Its admissible domain is therefore the positive
%integers: a count of measurement replications entering a mean cannot be zero,
%negative, or fractional. Before this guard nothing checked it and this file has
%no try/catch, so each bad entry produced a plausible-looking answer instead of
%a message -- blank gave "NaN CI [NaN NaN]" under a title reading "for NaN
%Trials"; a negative value pushed the coefficient outside [0,1]; and a complex
%literal crashed later, in quantile().
%
%Zero is worth stating precisely, because it does NOT behave uniformly. For
%reltype 1 and 3 only the error term carries obs, so obs = 0 makes it Inf and
%the coefficient prints as exactly "0.00 CI [0.00 0.00]" -- a publishable-
%looking number. For reltype 2 (coefficient of stability) obs also divides the
%UNIVERSE score (psyrat_rel_trt.m:271, :310), so it is Inf/(Inf+Inf) = NaN
%instead. Both are wrong; only the first is quietly plausible.
%
%~isreal LEADS because isnan is false for a complex and the ordering test reads
%the real part alone. mod() also rejects +Inf (mod(Inf,1) is NaN), and -Inf is
%caught earlier by ntrls < 1, so neither is covered separately.
%
%Floor is 1, not the <= 1 used by the vs-trials PLOT fields in
%psyrat_startview_sing/trt. Those reject 1 because their value becomes a plot
%RANGE endpoint (x = trials(1):trials(2)), where a single point is a degenerate
%line -- not because the colon expression is invalid, since 1:1 is perfectly
%legal. Here obs is a scalar and a single-trial composite is a legitimate, if
%uninformative, D-study target. Note those siblings also carry no integrality
%test, so this guard is their shape plus a mod() term, not a copy.
%
%The field starts blank and has no defensible default, so it is REQUIRED --
%hence errordlg + refocus + return, the house contract for required fields,
%rather than the silent fallback used by optional overrides such as
%psyrat_get_nocc.
ntrls = str2double(varargin{4}.String);
if ~isreal(ntrls) || isnan(ntrls) || ntrls < 1 || mod(ntrls,1) ~= 0
    %B21 stage 1 (2026-08-16): modal + purpose title. The single-argument
    %form was non-modal and untitled, opening at a fixed position the
    %Specify Inputs figure covers at default placement -- the user saw
    %NOTHING on a rejected entry (observed live twice). Modal raises it,
    %and the same-title replacement keeps repeated rejections from
    %stacking into an ignoring-looking pile (the B22 half).
    errordlg(['Please specify a whole number of ' L.units ' (1 or more) ' ...
        'to estimate a new reliability coefficient'],...
        'Invalid trial count','modal');
    if ishghandle(varargin{4})
        uicontrol(varargin{4});
    end
    return;
end

%use the SAME effective number of occasions (n'_o) that the overall
%coefficient used so the recalculated estimate stays on the selected
%single- vs multi-occasion estimand (audit sec.14). Older result structs
%without the setting fall back to the single-occasion default of 1.
if isfield(psyrat_data.relsummary,'nocc') && ...
        ~isempty(psyrat_data.relsummary.nocc)
    nocc = psyrat_data.relsummary.nocc;
else
    nocc = 1;
end

%place psyrat_data.data in REL to work with
REL = psyrat_data.rel;

%check whether any groups exist
if strcmpi(REL.groups,'none')
    ngroups = 1;
    %gnames = cellstr(REL.groups);
    gnames ={''};
else
    ngroups = length(REL.groups);
    gnames = REL.groups(:);
end

%check whether any events exist
if strcmpi(REL.events,'none')
    nevents = 1;
    %enames = cellstr(REL.events);
    enames = {''};
else
    nevents = length(REL.events);
    enames = REL.events(:);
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

%extract information from REL and store in data for crunching
switch analysis
    case 1 %1 - no groups or event types to consider
        
        gloc = 1;
        eloc = 1;
        
        data.g(gloc).e(eloc).label = REL.out.labels{gloc};
        data.g(gloc).e(eloc).mu.raw = psyrat_draw_column(REL.out.mu,gloc);
        data.g(gloc).e(eloc).original_reml_point = psyrat_fitlme_point(REL,gloc);
        data.g(gloc).e(eloc).sig_id.raw = psyrat_draw_column(REL.out.sig_id,gloc);
        data.g(gloc).e(eloc).sig_occ.raw = psyrat_draw_column(REL.out.sig_occ,gloc);
        data.g(gloc).e(eloc).sig_trl.raw = psyrat_draw_column(REL.out.sig_trl,gloc);
        data.g(gloc).e(eloc).sig_trlxid.raw = psyrat_draw_column(REL.out.sig_trlxid,gloc);
        data.g(gloc).e(eloc).sig_occxid.raw = psyrat_draw_column(REL.out.sig_occxid,gloc);
        data.g(gloc).e(eloc).sig_trlxocc.raw = psyrat_draw_column(REL.out.sig_trlxocc,gloc);
        data.g(gloc).e(eloc).sig_err.raw = psyrat_draw_column(REL.out.sig_err,gloc);
        data.g(gloc).e(eloc).elabel = cellstr('none');
        data.g(gloc).glabel = gnames(gloc);
        
    case 2 %2 - possible multiple groups but no event types to consider
        
        eloc = 1;
        
        for gloc=1:length(REL.out.labels)
            
            data.g(gloc).e(eloc).label = REL.out.labels{gloc};
            data.g(gloc).e(eloc).mu.raw = psyrat_draw_column(REL.out.mu,gloc);
            data.g(gloc).e(eloc).original_reml_point = psyrat_fitlme_point(REL,gloc);
            data.g(gloc).e(eloc).sig_id.raw = psyrat_draw_column(REL.out.sig_id,gloc);
            data.g(gloc).e(eloc).sig_occ.raw = psyrat_draw_column(REL.out.sig_occ,gloc);
            data.g(gloc).e(eloc).sig_trl.raw = psyrat_draw_column(REL.out.sig_trl,gloc);
            data.g(gloc).e(eloc).sig_trlxid.raw = psyrat_draw_column(REL.out.sig_trlxid,gloc);
            data.g(gloc).e(eloc).sig_occxid.raw = psyrat_draw_column(REL.out.sig_occxid,gloc);
            data.g(gloc).e(eloc).sig_trlxocc.raw = psyrat_draw_column(REL.out.sig_trlxocc,gloc);
            data.g(gloc).e(eloc).sig_err.raw = psyrat_draw_column(REL.out.sig_err,gloc);
            data.g(gloc).e(eloc).elabel = cellstr('none');
            data.g(gloc).glabel = gnames(gloc);
            
        end
        
    case 3 %3 - possible event types but no groups to consider
        
        gloc = 1;
        
        for eloc=1:length(REL.out.labels)
            
            data.g(gloc).e(eloc).label = REL.out.labels{eloc};
            data.g(gloc).e(eloc).mu.raw = psyrat_draw_column(REL.out.mu,eloc);
            data.g(gloc).e(eloc).original_reml_point = psyrat_fitlme_point(REL,eloc);
            data.g(gloc).e(eloc).sig_id.raw = psyrat_draw_column(REL.out.sig_id,eloc);
            data.g(gloc).e(eloc).sig_occ.raw = psyrat_draw_column(REL.out.sig_occ,eloc);
            data.g(gloc).e(eloc).sig_trl.raw = psyrat_draw_column(REL.out.sig_trl,eloc);
            data.g(gloc).e(eloc).sig_trlxid.raw = psyrat_draw_column(REL.out.sig_trlxid,eloc);
            data.g(gloc).e(eloc).sig_occxid.raw = psyrat_draw_column(REL.out.sig_occxid,eloc);
            data.g(gloc).e(eloc).sig_trlxocc.raw = psyrat_draw_column(REL.out.sig_trlxocc,eloc);
            data.g(gloc).e(eloc).sig_err.raw = psyrat_draw_column(REL.out.sig_err,eloc);
            data.g(gloc).e(eloc).elabel = enames(eloc);
            data.g(gloc).glabel = gnames(gloc);
            
        end
        
    case 4 %4 - possible groups and event types to consider
        for ii=1:length(REL.out.labels)
            
            %use the underscores that were added in psyrat_computevarcomp to
            %differentiate where the group and event the data are for
            lblstr = strsplit(REL.out.labels{ii},'_;_');
            
            eloc = find(ismember(enames,lblstr(2)));
            gloc = find(ismember(gnames,lblstr(1)));
            
            data.g(gloc).e(eloc).label = REL.out.labels{ii};
            data.g(gloc).e(eloc).mu.raw = psyrat_draw_column(REL.out.mu,ii);
            data.g(gloc).e(eloc).original_reml_point = psyrat_fitlme_point(REL,ii);
            data.g(gloc).e(eloc).sig_id.raw = psyrat_draw_column(REL.out.sig_id,ii);
            data.g(gloc).e(eloc).sig_occ.raw = psyrat_draw_column(REL.out.sig_occ,ii);
            data.g(gloc).e(eloc).sig_trl.raw = psyrat_draw_column(REL.out.sig_trl,ii);
            data.g(gloc).e(eloc).sig_trlxid.raw = psyrat_draw_column(REL.out.sig_trlxid,ii);
            data.g(gloc).e(eloc).sig_occxid.raw = psyrat_draw_column(REL.out.sig_occxid,ii);
            data.g(gloc).e(eloc).sig_trlxocc.raw = psyrat_draw_column(REL.out.sig_trlxocc,ii);
            data.g(gloc).e(eloc).sig_err.raw = psyrat_draw_column(REL.out.sig_err,ii);
            data.g(gloc).e(eloc).elabel = enames(eloc);
            data.g(gloc).glabel = gnames(gloc);
            
        end
end %switch analysis

%compute reliability data for each group and event
switch analysis
    case 1 %no groups or event types to consider
        
        %the same generic structure is used for relsummary, so the event
        %and group locations will both be 1 for the data
        eloc = 1;
        gloc = 1;
        
        %compute reliabiltiy
        [llrel,mrel,ulrel] = psyrat_rel_with_point(@psyrat_rel_trt,data.g(gloc).e(eloc),...
            'gcoeff',psyrat_data.relsummary.gcoeff,...
            'reltype',psyrat_data.relsummary.reltype,...
            'bp',data.g(gloc).e(eloc).sig_id.raw,...
            'bo',data.g(gloc).e(eloc).sig_occ.raw,...
            'bt',data.g(gloc).e(eloc).sig_trl.raw,...
            'txp',data.g(gloc).e(eloc).sig_trlxid.raw,...
            'oxp',data.g(gloc).e(eloc).sig_occxid.raw,...
            'txo',data.g(gloc).e(eloc).sig_trlxocc.raw,...
            'err',data.g(gloc).e(eloc).sig_err.raw,...
            'obs', ntrls,'nocc',nocc,'CI',psyrat_data.relsummary.ciperc);
        
        newrelsummary.group(gloc).event(eloc).rel.m = mrel;
        newrelsummary.group(gloc).event(eloc).rel.ll = llrel;
        newrelsummary.group(gloc).event(eloc).rel.ul = ulrel;
        
    case 2 %possible multiple groups but no event types to consider
        
        
        %since the same generic structure is used for relsummary, the event
        %location will be defined as 1.
        eloc = 1;
        
        for gloc=1:ngroups %loop through each group
            
            %compute reliabiltiy
            [llrel,mrel,ulrel] = psyrat_rel_with_point(@psyrat_rel_trt,data.g(gloc).e(eloc),...
                'gcoeff',psyrat_data.relsummary.gcoeff,...
                'reltype',psyrat_data.relsummary.reltype,...
                'bp',data.g(gloc).e(eloc).sig_id.raw,...
                'bo',data.g(gloc).e(eloc).sig_occ.raw,...
                'bt',data.g(gloc).e(eloc).sig_trl.raw,...
                'txp',data.g(gloc).e(eloc).sig_trlxid.raw,...
                'oxp',data.g(gloc).e(eloc).sig_occxid.raw,...
                'txo',data.g(gloc).e(eloc).sig_trlxocc.raw,...
                'err',data.g(gloc).e(eloc).sig_err.raw,...
                'obs',ntrls,'nocc',nocc,'CI',psyrat_data.relsummary.ciperc);
            
            newrelsummary.group(gloc).event(eloc).rel.m = mrel;
            newrelsummary.group(gloc).event(eloc).rel.ll = llrel;
            newrelsummary.group(gloc).event(eloc).rel.ul = ulrel;
            
        end
        
    case 3 %possible event types but no groups to consider
        
        %since the relsummary structure is generic for any number of groups
        %or events, the data will count as being from 1 group.
        gloc = 1;
        
        %cylce through each event
        for eloc=1:nevents
            
            %compute reliabiltiy
            [llrel,mrel,ulrel] = psyrat_rel_with_point(@psyrat_rel_trt,data.g(gloc).e(eloc),...
                'gcoeff',psyrat_data.relsummary.gcoeff,...
                'reltype',psyrat_data.relsummary.reltype,...
                'bp',data.g(gloc).e(eloc).sig_id.raw,...
                'bo',data.g(gloc).e(eloc).sig_occ.raw,...
                'bt',data.g(gloc).e(eloc).sig_trl.raw,...
                'txp',data.g(gloc).e(eloc).sig_trlxid.raw,...
                'oxp',data.g(gloc).e(eloc).sig_occxid.raw,...
                'txo',data.g(gloc).e(eloc).sig_trlxocc.raw,...
                'err',data.g(gloc).e(eloc).sig_err.raw,...
                'obs',ntrls,'nocc',nocc,'CI',psyrat_data.relsummary.ciperc);
            
            newrelsummary.group(gloc).event(eloc).rel.m = mrel;
            newrelsummary.group(gloc).event(eloc).rel.ll = llrel;
            newrelsummary.group(gloc).event(eloc).rel.ul = ulrel;
            
        end
        
    case 4 %groups and event types to consider
        
        %cycle through each event
        for eloc=1:nevents
            
            %cycle through each group
            for gloc=1:ngroups
                
                %compute reliability
                [llrel,mrel,ulrel] = psyrat_rel_with_point(@psyrat_rel_trt,data.g(gloc).e(eloc),...
                    'gcoeff',psyrat_data.relsummary.gcoeff,...
                    'reltype',psyrat_data.relsummary.reltype,...
                    'bp',data.g(gloc).e(eloc).sig_id.raw,...
                    'bo',data.g(gloc).e(eloc).sig_occ.raw,...
                    'bt',data.g(gloc).e(eloc).sig_trl.raw,...
                    'txp',data.g(gloc).e(eloc).sig_trlxid.raw,...
                    'oxp',data.g(gloc).e(eloc).sig_occxid.raw,...
                    'txo',data.g(gloc).e(eloc).sig_trlxocc.raw,...
                    'err',data.g(gloc).e(eloc).sig_err.raw,...
                    'obs',ntrls,'nocc',nocc,'CI',psyrat_data.relsummary.ciperc);
                
                newrelsummary.group(gloc).event(eloc).rel.m = mrel;
                newrelsummary.group(gloc).event(eloc).rel.ll = llrel;
                newrelsummary.group(gloc).event(eloc).rel.ul = ulrel;
                
            end
        end
        
        
end %switch analysis


%create placeholders for displaying data in tables in guis
label = {};
overallrel = {};
new_trls = {};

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
        
        %create a string with the reliability point estimate and credible
        %interval for overall data
        overallrel{end+1} = sprintf(' %0.2f CI [%0.2f %0.2f]',...
            newrelsummary.group(gloc).event(eloc).rel.m,...
            newrelsummary.group(gloc).event(eloc).rel.ll,...
            newrelsummary.group(gloc).event(eloc).rel.ul);
        
        new_trls{end+1} = ntrls;
        
    end
end


%create table to describe the data including all trials
overalltable = table(label',overallrel',new_trls');

switch psyrat_data.relsummary.gcoeff_name
    case 'dep'
        rel_name = 'Dependability';
    case 'gen'
        rel_name = 'Generalizability';
end

overalltable.Properties.VariableNames = {'Label', ...
    rel_name, ['Num_' L.Units]};

%define parameters for figure size
%F5: 151 + 120 + 100 = 371 px of columns + margins and grid slack
%(G104: the coefficient column holds 'Generalizability'; capped at the display)
figwidth = 450;
figwidth = psyrat_fitfigwidth(figwidth);   %G104: capped at the display width (the table scrolls when capped)
figheight = 350;

%define space between rows and first row location
rowspace = 25;
row = figheight - rowspace*2;

%create a gui for displaying the overall trial information
psyrat_overall= psyrat_newfigure('unit','pix',...
    'position',[1150 150 figwidth figheight],...
    'menub','no',...
    'Tag','psyrat_output',...
    'name',sprintf('%s Analyses for %d %s',...
    rel_name,ntrls,L.Units),...
    'numbertitle','off',...
    'resize','off');

%Start a table
t = uitable('Parent',psyrat_overall,'Position',...
    [25 100 figwidth-50 figheight-175],...
    'Data',table2cell(overalltable));
set(t,'ColumnName',{'Label' ...
    rel_name L.NumSymbol});
set(t,'ColumnWidth',{151 120 100});
set(t,'RowName',[]);
%Reserve room for a vertical scrollbar in multirow results.
scrollbarAllowance = 18 * (height(overalltable) > 1);
figwidth = psyrat_fit_uitable(t, figwidth, scrollbarAllowance);
movegui(psyrat_overall,'onscreen');   %G104: slide the window inside the display, never off it

%Print the name of the loaded dataset
uicontrol(psyrat_overall,'Style','text','fontsize',16,...
    'HorizontalAlignment','center',...
    'String',sprintf('Overall %s',rel_name),...
    'Position',[0 row figwidth 25]);


psyrat_d_occasion_figure_note(psyrat_overall, ...
    psyrat_d_summary_notice(psyrat_data,'gcoeff'));
psyrat_figure_top_note(psyrat_overall,psyrat_trt_coeflabel(psyrat_data),'psyrat_trt_coefficient_note');
movegui(psyrat_overall,'onscreen');

end

function value = local_id_csv_field(value)
%One identity field, not a whole CSV row.
value = char(string(value));
if contains(value,',') || contains(value,'"') || contains(value,newline) || contains(value,char(13))
    value = ['"' strrep(value,'"','""') '"'];
end
end
