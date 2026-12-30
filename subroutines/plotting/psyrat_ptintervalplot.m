function ptintplot = psyrat_ptintervalplot(varargin)
%Plot the a point estimate with its associated confidence interval
%
%psyrat_ptintervalplot('psyrat_data',psyrat_data,'stat','bet')
%
%
%Inputs
% psyrat_data - PsyRAT data structure array. Variance components should
%  be included.
% stat - three options:
%  ICC - to plot ICC estimates
%  Bet - to plot between-subject standard deviations
%  Wit - to plot within-subject standard deviations
%
%Optional input
% CI - confidence interval width. Decimal from 0 to 1. (default: .95)
%
%Outputs
% ptintplot - figure handle for the plot
% figure that displays a point estimate and its credible interval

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
    
    %check if stat was specified.
    %If it is not found, set as default: 2.
    ind = find(strcmpi('stat',varargin),1);
    if ~isempty(ind)
        stat = varargin{ind+1};
        %make sure depline is 1, 2, or 3
        if ~strcmpi('ICC',stat) && ~strcmpi('Bet',stat) &&...
                ~strcmpi('Wit',stat)
            error('varargin:stat',... %Error code and associated error
                strcat('WARNING: stat not properly specified \n\n',...
                'Please input the stat for the plot\n',...
                'ICC - to plot ICC estimates\n',...
                'Bet - to plot between-subject standard deviations\n',...
                'Wit - to plot within-subject standard deviations\n',...
                'See help psyrat_ptintervalplot for more information \n'));
        end
    else
        error('varargin:stat',... %Error code and associated error
            strcat('WARNING: stat not specified \n\n',...
            'Please input the stat for the plot\n',...
            'ICC - to plot ICC estimates\n',...
            'Bet - to plot between-subject standard deviations\n',...
            'Wit - to plot within-subject standard deviations\n',...
            'See help psyrat_ptintervalplot for more information \n'));
    end
    
    %check if CI was specified.
    %If it is not found, set default as 95%
    ind = find(strcmpi('CI',varargin),1);
    if ~isempty(ind)
        ciperc = varargin{ind+1};
        if ciperc > 1 || ciperc < 0
            error('varargin:ci',... %Error code and associated error
                strcat('WARNING: Size of credible interval should',...
                ' be a value between 0 and 1\n',...
                'A value of ',sprintf(' %2.2f',ciperc),...
                ' is invalid\n',...
                'See help psyrat_depvtrialsplot for more information \n'));
        end
    else
        ciperc = .95; %default: 95%
    end
    
end

%make sure the user understood the the CI input is width not edges, if
%inputted incorrectly, provide a warning, but don't change
if ciperc < .5
    str = sprintf(' %2.0f%%',100*ciperc);
    warning('ci:width',... %Warning code and associated warning
        strcat('WARNING: Size of credible interval is small \n\n',...
        'User specified a credible interval width of ',str,'%\n',...
        'If this was intended, ignore this warning.\n'));
end

if strcmpi(stat,'wit') && psyrat_gaussian9_origin(psyrat_data.rel)
    ptintplot = figure('Tag','psyrat_output','NumberTitle','off',...
        'Name','Within-Person Standard Deviations','Position',[125 65 620 140]);
    notes = psyrat_gaussian9_notes(psyrat_data.rel);
    annotation(ptintplot,'textbox',[.05 .18 .90 .64],'String',notes{1},...
        'Interpreter','none','EdgeColor','none','FontSize',12,'VerticalAlignment','middle');
    return
end

meanNotice = psyrat_gamma_trt_mean_notice(psyrat_data.rel);
intervalOnly = ~isempty(meanNotice) && ~strcmpi(stat,'icc');
if intervalOnly
    % As before, crossed-scale intervals use the summary's CI level.
    ciedge = psyrat_gamma_trt_ciedge(psyrat_data.relsummary);
    intervalStatus = strings(0,1);
    fields = struct('bet','sig_id','wit','sig_err');
    field = fields.(lower(stat));
    plotStyle = {'Marker','none','LineStyle','none','LineWidth',1};
else
    plotStyle = {'Marker','.','MarkerSize',15,'LineWidth',1};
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

ptintplot = figure;
set(gcf,'Tag','psyrat_output');
ptintplot.Position = [125 65 900 450];
fsize = 16;
set(gcf,'NumberTitle','Off');
ptest = zeros(nevents,ngroups);
llest = zeros(nevents,ngroups);
ulest = zeros(nevents,ngroups);
offsetm = zeros(nevents,ngroups);
%side by side within an event; more than three groups need more room, and each
%group its own place (G229)
halfspread = .4/ngroups;
if ngroups > 3
    halfspread = .3;
end
spread = 0;
if ngroups > 1
    spread = linspace(-halfspread,halfspread,ngroups);
end

if ~strcmp(psyrat_data.rel.analysis,'ic_sserrvar')
    
    %grab icc information for each event and group
    for gloc=1:ngroups
        for eloc=1:nevents
            %        ptest(eloc,gloc) = relsummary.group(gloc).event(eloc).icc.m;
            %        llest(eloc,gloc) = relsummary.group(gloc).event(eloc).icc.m...
            %            - relsummary.group(gloc).event(eloc).icc.ll;
            %        ulest(eloc,gloc) = relsummary.group(gloc).event(eloc).icc.ul...
            %            - relsummary.group(gloc).event(eloc).icc.m;
            
            if intervalOnly
                draws = psyrat_gamma_trt_draws(psyrat_data,gloc,eloc,field);
                stats = psyrat_gamma_trt_interval(draws,ciedge);
                intervalStatus(end+1) = string(stats.interval_status); %#ok<AGROW>
                % The lower bound anchors the bar. No point is drawn.
                ptest(eloc,gloc) = stats.ll;
                llest(eloc,gloc) = 0;
                ulest(eloc,gloc) = stats.ul - stats.ll;
            else
                %pull stat-specific information
                switch lower(stat)
                    case 'icc'
                        llest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).icc.m -...
                            psyrat_data.relsummary.group(gloc).event(eloc).icc.ll;
                        ptest(eloc,gloc) = psyrat_data.relsummary.group(gloc).event(eloc).icc.m;
                        ulest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).icc.ul -...
                            psyrat_data.relsummary.group(gloc).event(eloc).icc.m;
                    case 'bet'
                        llest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).betsd.m -...
                            psyrat_data.relsummary.group(gloc).event(eloc).betsd.ll;
                        ptest(eloc,gloc) = psyrat_data.relsummary.group(gloc).event(eloc).betsd.m;
                        ulest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).betsd.ul -...
                            psyrat_data.relsummary.group(gloc).event(eloc).betsd.m;
                    case 'wit'
                        llest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).witsd.m -...
                            psyrat_data.relsummary.group(gloc).event(eloc).witsd.ll;
                        ptest(eloc,gloc) = psyrat_data.relsummary.group(gloc).event(eloc).witsd.m;
                        ulest(eloc,gloc) = ...
                            psyrat_data.relsummary.group(gloc).event(eloc).witsd.ul -...
                            psyrat_data.relsummary.group(gloc).event(eloc).witsd.m;
                end

            end

            %figure out spacing for plot
            offsetm(eloc,gloc) = eloc + spread(gloc);
            
        end
    end
    
else
    %grab icc information for each event and group. The width is the one stored
    %with the summary, as in the other designs (G229).
    if isfield(psyrat_data.relsummary,'ciperc'); ciperc = psyrat_data.relsummary.ciperc; end
    ciedge = (1-ciperc)/2;
    for gloc=1:ngroups
        for eloc=1:nevents
           
            %pull stat-specific information
            
            switch lower(stat)
                case 'bet'
                    %gro_sds already holds sigma_p as a STANDARD DEVIATION, so
                    %summarize the draws directly. Taking sqrt() here would
                    %report sigma_p^(1/2), which is not a physical quantity.
                    %Matches psyrat_variancet's sserr branch and the 'wit' case
                    %below, both of which summarize on the SD scale.
                    bp_sd = cell2mat(psyrat_data.relsummary.data.g(gloc).e(eloc).gro_sds(:,1));

                    ptest(eloc,gloc) = mean(bp_sd);
                    llest(eloc,gloc) = mean(bp_sd) - ...
                        quantile(bp_sd,ciedge);
                    ulest(eloc,gloc) = quantile(bp_sd,1-ciedge) - ...
                        mean(bp_sd);

                case 'wit'
                    
                    pop_sdlog = psyrat_data.relsummary.data.g(gloc).e(eloc).pop_sdlog;
                    
                    %posterior mean of the SD, as in psyrat_variancet (G200)
                    wit_m = mean(exp(pop_sdlog));
                    ptest(eloc,gloc) = wit_m;
                    llest(eloc,gloc) = wit_m - exp(quantile(pop_sdlog,ciedge));
                    ulest(eloc,gloc) = exp(quantile(pop_sdlog,1-ciedge)) - wit_m;
            end
            
            %figure out spacing for plot
            offsetm(eloc,gloc) = eloc + spread(gloc);
            
        end
    end
end

%find the dimensions
[e,g] = size(ptest);

% An original-fit coefficient can legitimately fall outside a percentile
% interval. Draw its marker and the two bootstrap endpoints independently.
outside = any(llest(:) < 0 | ulest(:) < 0);
if outside
    hold on
    ptintplot = gobjects(1,g);
    for i = 1:g
        lowEndpoint = ptest(:,i) - llest(:,i);
        highEndpoint = ptest(:,i) + ulest(:,i);
        mid = (lowEndpoint + highEndpoint)/2;
        halfwidth = (highEndpoint - lowEndpoint)/2;
        ptintplot(i) = plot(offsetm(:,i),ptest(:,i),'.','MarkerSize',15,...
            'DisplayName',gnames{i});
        errorbar(offsetm(:,i),mid,halfwidth,halfwidth,'LineStyle','none',...
            'Color',ptintplot(i).Color,'HandleVisibility','off');
    end
    hold off
elseif ~(g > 1 && e == 1)
    ptintplot = errorbar(offsetm,ptest,llest,ulest,plotStyle{:});
elseif g > 1 && e == 1
    hold on
    for i = 1:g
        ptintplot = errorbar(offsetm(i),ptest(i),llest(i),ulest(i),plotStyle{:},...
            'DisplayName',gnames{i});
        legend('-DynamicLegend');
    end
    hold off
end

%add plot-specific title and y-labels
switch lower(stat)
    case 'icc'
        set(gcf,'Name','ICC Estimates');
        ylabel('Intraclass Correlation Coefficient','FontSize',fsize);
    case 'bet'
        set(gcf,'Name','Between-Person Standard Deviations');
        ylabel('Between-Person Standard Deviations','FontSize',fsize);
    case 'wit'
        set(gcf,'Name','Within-Person Standard Deviations');
        ylabel('Within-Person Standard Deviations','FontSize',fsize);
end

%remove extra lines
if nevents > 1
    for i = 1:length(ptintplot)
        ptintplot(i).LineStyle = 'none';
    end
end

%fix axes
ptintplot(1).Parent.XLim = [0 nevents+1+.25];
if intervalOnly
    upper = ulest+ptest;
    upper = upper(isfinite(upper));
    if ~isempty(upper)
        ptintplot(1).Parent.YLim = [0 max(upper)+.05];
    end
    if nevents > 1
        xlabel('Event','FontSize',fsize);
    end
    if isempty(ciedge)
        notes = {meanNotice; 'Credible interval width unavailable.'};
    elseif ~isfinite(ciedge) || ciedge < 0 || ciedge > .5
        notes = {meanNotice; 'Invalid credible interval width.'};
    else
        notes = {sprintf('%g%% credible intervals.',100*psyrat_data.relsummary.ciperc); meanNotice};
    end
    if ~isempty(ciedge) && any(intervalStatus == "missing")
        notes{end+1} = 'Some intervals are unavailable.';
    end
    if any(intervalStatus == "invalid")
        notes{end+1} = 'Some intervals have invalid inputs.';
    end
    if any(intervalStatus == "noninterior")
        notes{end+1} = 'A 100% credible interval is unavailable.';
    end
    % Assign the title after the final axes font size and rotation.
elseif nevents == 1
    ptintplot(1).Parent.YLim = [0 max(ptest + max(0,ulest),[],'all')+.05];
elseif nevents > 1
    ptintplot(1).Parent.YLim = [0 max(ptest + max(0,ulest),[],'all')+.05];
    xlabel('Event','FontSize',fsize);
end

ptintplot(1).Parent.XTick = 1:nevents;
ptintplot(1).Parent.XTickLabel = enames;
%Interpreter none on the tick labels and (below) the legend: an underscored
%event or group name (inc_cor) must print literally, where the default TeX
%interpreter would subscript the character after the underscore.
ptintplot(1).Parent.TickLabelInterpreter = 'none';
ptintplot(1).Parent.FontSize = fsize;



% Without groups there is no key: a blank legend would place another interval
% symbol inside the axes that looks like an estimate (G244).
if ~isequal(gnames,{''})
    if outside || ~(g > 1 && e == 1)
        pl = legend(ptintplot);
        pl.String = gnames;
    end
    ptintplot(1).Parent.Legend.Interpreter = 'none';
    legend('boxoff');
end

%change axis location and rotate plot
ptintplot(1).Parent.YAxisLocation = 'right';
camroll(-90);
if intervalOnly
    title(ptintplot(1).Parent,notes,'FontSize',11,'Interpreter','none');
else
    %G229: say what the bars are. Analysis 6 computes them here at ciperc, the
    %other designs show the intervals of the summary.
    width = ciperc;
    if ~strcmp(psyrat_data.rel.analysis,'ic_sserrvar')
        width = [];
        if isfield(psyrat_data.relsummary,'ciperc')
            width = psyrat_data.relsummary.ciperc;
        end
    end
    kind = psyrat_interval_label(psyrat_data.rel,'lower');
    if isempty(width)
        note = ['Bars: ' kind 's.'];
    else
        note = sprintf('Bars: %g%% %ss.',100*width,kind);
    end
    title(ptintplot(1).Parent,note,'FontSize',11,'FontWeight','normal','Interpreter','none');
end

if strcmpi(stat,'icc')
    psyrat_d_occasion_figure_note(gcf, ...
        psyrat_d_summary_notice(psyrat_data,'gcoeff'));
    psyrat_figure_top_note(gcf,psyrat_trt_coeflabel(psyrat_data,'noocc'),'psyrat_trt_coefficient_note');   %G187
end


end
