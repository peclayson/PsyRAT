function psyrat_checktraceplots(REL,varargin)
%View trace plots of Stan parameters and ask the user whether Stan should
% rerun or save the outputs
%
%
%To identify whether the estimates are stable, they should look like "fat,
% hairy caterpillars".
%
%Input:
% REL - output from stan after running data through psyrat_computevarcomp
%
%Optional Input:
% askuser - displays a gui asking the user whether to rerun the model. 0 -
%  no (default); 1 - yes
%
%Output:
% No output generated. The user's choice will be checked in psyrat_startproc
%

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

if nargin == 0 || isempty(REL)
    error('REL:notfound',...
        strcat('ERROR: Input is incomplete \n\n',...
        'REL from the psyrat_computevarcomp function is needed\n',...
        'See help for psyrat_checktraceplots more information'));
end

if ~isempty(varargin)
    %the optional inputs check assumes that there was an even number of
    %optional inputs entered. If not, an error will displayed and the
    %script will terminate.
    if mod(length(varargin),2)
        error('varargin:incomplete',... %Error code and associated error
            strcat('WARNING: Optional inputs are incomplete \n\n',...
            'Make sure each variable input is paired with a value \n',...
            'See help psyrat_relfigures for more information on optional inputs'));
    end
    
    %check whether askuser was provided
    ind = find(strcmp('askuser',varargin),1);
    if ~isempty(ind)
        askuser = varargin{ind+1};
    else
        askuser = 0;
    end
else
    askuser = 0;
end

%Bootstrap replicates are independent refits, not MCMC chains. In particular,
%unequal successful counts must never be reshaped using the sampling setting.
if isfield(REL,'engine') && strcmpi(REL.engine,'fitlme')
    msg = ['MCMC trace plots do not apply to REML parametric-bootstrap refits. ' ...
        psyrat_engine_notice(REL)];
    warning('PsyRAT:bootstrapTraceUnavailable','%s',msg);
    if askuser; warndlg(msg,'Bootstrap diagnostics'); end
    return;
end

if isfield(REL,'nsampling') && ~isempty(REL.nsampling)
    nsamples = REL.nsampling;
else
    nsamples = max(floor(REL.niter/2),1);
end

if strcmp(REL.analysis,'ic')
    
    %pull number of groups and events
    if strcmp(REL.events,'none')
        nevents = 1;
    else
        nevents = length(REL.events);
    end
    
    if strcmp(REL.groups,'none')
        ngroups = 1;
    else
        ngroups = length(REL.groups);
    end

    
    %one group and event: the label is plain text, not a list (G196)
    REL.out.labels = cellstr(REL.out.labels);
    REL.out.mu = local_chain_order(REL.out.mu,REL);
    REL.out.sig_u = local_chain_order(REL.out.sig_u,REL);
    REL.out.sig_e = local_chain_order(REL.out.sig_e,REL);

    %create an x-axis for the number of observations
    x = 1:nsamples;
    
    %create an empty array for storing information into
    tpdata = zeros(nsamples,REL.nchains);
    
    %define how many subplots are needed
    xplots = 3;
    yplots = nevents * ngroups;
    
    %create the figure
    tplots = figure;
    set(gcf,'NumberTitle','Off');
    tplots.Position = [125 1100 1000 1100];
    fsize = 16;
    set(gcf,'Name', 'Trace Plots of Stan Parameters');
    
    trackwhichplot = 1;
    countgroupevent = 1;
    nrow = 1;
    
    %Create the trace plots for each parameter
    for nplot=1:(yplots * 3)
        subplot(yplots,xplots,nplot);
        
        %keep track of which plot is being plotted so it ends up in the
        %appropriate column with the appropriate labels
        if trackwhichplot == 1
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.mu(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            if contains(REL.out.labels,'_;_')
                str = strsplit(REL.out.labels{countgroupevent},'_;_');
                str = [str{1} ' - ' str{2}];
            else
                str = REL.out.labels{countgroupevent};
            end
            
            ylabel(str,'FontSize',fsize,'Interpreter','none');
            
            if nrow == 1
                title('mu');
            end
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 2
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_u(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            if nrow == 1
                title('sig_u');
            end
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 3
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_e(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            if nrow == 1
                title('sig_e');
            end
            
            trackwhichplot = 1;
            nrow = nrow + 1;
            countgroupevent = countgroupevent + 1;
        end
        xlim([0 nsamples]);
    end
    
elseif strcmp(REL.analysis,'trt')
    
    %create an x-axis for the number of observations
    x = 1:nsamples;
    
    %create an empty array for storing information into
    tpdata = zeros(nsamples,REL.nchains);
    
    %define how many subplots are needed
    xplots = 8;
    yplots = nevents * ngroups;
    
    %create the figure
    tplots = figure;
    set(gcf,'NumberTitle','Off');
    tplots.Position = [125 1100 1500 1100];
    fsize = 16;
    set(gcf,'Name', 'Trace Plots of Stan Parameters');
    
    trackwhichplot = 1;
    coungroupevent = 1;
    nrow = 1;
    
    %Create the trace plots for each parameter
    for nplot=1:(yplots * xplots)
        
        subplot(yplots,xplots,nplot);
        
        %keep track of which plot is being plotted so it ends up in the
        %appropriate column with the appropriate labels
        if trackwhichplot == 1
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.mu(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            if contains(REL.out.labels,'_;_')
                str = strsplit(REL.out.labels{coungroupevent},'_;_');
                str = [str{1} ' - ' str{2}];
            else
                str = REL.out.labels;
            end
            
            ylabel(str,'FontSize',fsize,'Interpreter','none');
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 2
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_id(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 3
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_occ(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 4
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_trl(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 5
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_trlxid(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 6
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_occxid(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 7
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_trlxocc(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = trackwhichplot + 1;
            
        elseif trackwhichplot == 8
            
            for jj = 1:REL.nchains
                tpdata(:,jj) = REL.out.sig_err(((jj-1)*nsamples)+1:...
                    jj*nsamples,nrow);
            end
            
            plot(x,tpdata);
            
            printtitles(yplots,nplot,fsize,REL.analysis);
            
            trackwhichplot = 1;
            coungroupevent = coungroupevent + 1;
            nrow = nrow + 1;
            
        end
        
        xlim([0 nsamples]);
    end
     
end

%tag the gui so it can be closed in  psyrat_computevarcompwarp
%Namespaced 'psyrat_' so psyrat_start's prefix-scoped teardown reaches it
%(B48). The earlier reasoning that this window can never outlive estimation
%was wrong: if the rerun prompt is dismissed with the window X, guidata on
%the now-absent handle throws in psyrat_computevarcompwarp before that
%function's own close/delete of this figure is reached, so it can survive.
%(G149 has since given the prompt a close handler and the caller an isempty
%guard, so that path now reaches the cleanup; the tag stays for teardown.)
tplots.Tag = 'psyrat_tplots';

if askuser == 1
    %define parameters for figure position
    figwidth = 500;
    figheight = 200;
    
    %define space between rows and first row location
    rowspace = 25;
    row = figheight - rowspace*2.5;
    
    %initialize gui
    %CloseRequestFcn: the window's close box answers "Do Not Rerun" (see
    %psyrat_traceclose below; tracker G149, mirroring G13 in
    %psyrat_reruncheck). Without it MATLAB's default closereq deleted the
    %figure, uiwait returned, and psyrat_computevarcompwarp's guidata call on
    %the empty handle errored AFTER the estimation had finished, before the
    %result was saved.
    psyrat_gui= psyrat_newfigure('unit','pix','Visible','off',...
        'position',[400 400 figwidth figheight],...
        'menub','no',...
        'numbertitle','off',...
        'resize','off',...
        'CloseRequestFcn',@psyrat_traceclose);
    
    movegui(psyrat_gui,'center');
    
    str = {'Would you like to rerun with more iterations?'};
    
    %Write text
    uicontrol(psyrat_gui,'Style','text','fontsize',16,...
        'HorizontalAlignment','center',...
        'String',str,...
        'Position',[0 row figwidth 50]);
    
    %Create a button that will not rerun the model
    uicontrol(psyrat_gui,'Style','push','fontsize',14,...
        'HorizontalAlignment','center',...
        'String',{'Do Not';'Rerun'},...
        'Position', [figwidth/8 25 figwidth/3 75],...
        'Callback',{@psyrat_setrerun,0,psyrat_gui});
    
    %Create button that will rerun the model with more iterations
    uicontrol(psyrat_gui,'Style','push','fontsize',14,...
        'HorizontalAlignment','center',...
        'String','Rerun',...
        'Position', [5*figwidth/8 25 figwidth/3 75],...
        'Callback',{@psyrat_setrerun,1,psyrat_gui});
    
    %display gui
    set(psyrat_gui,'Visible','on');
    
    %tag the gui
    psyrat_gui.Tag = 'psyrat_gui';
    
    %wait so the user can respond
    uiwait(psyrat_gui);
end

end

function draws = local_chain_order(stored,REL)
%Put stored draws back into chain order (G196). MatlabStan returns them in the
%order randperm(n) gives after rng(seed) (mcmc.m, permute_index), so blocks of
%rows are mixtures of all chains, not chains. Without a stored seed the order
%cannot be undone and the draws stay as they are.
draws = stored;
if ~isfield(REL,'seed') || isempty(REL.seed)
    return
end
state = rng;
restore = onCleanup(@() rng(state));
rng(REL.seed);
order = randperm(size(stored,1));
draws(order,:) = stored;
end

function psyrat_setrerun(varargin)
%to rerun or not to rerun the model
psyrat_gui = varargin{4};
guidata(psyrat_gui,varargin{3});
uiresume(psyrat_gui);

end

function psyrat_traceclose(varargin)
%the close box is the third way out of this prompt and it means "Do Not
%Rerun": store 0 and release uiwait, exactly as that button does, and leave
%the figure alive for psyrat_computevarcompwarp to close and delete (it does
%so after either button too). Deleting here would hand the caller an empty
%handle again (tracker G149).
psyrat_gui = varargin{1};
guidata(psyrat_gui,0);
uiresume(psyrat_gui);

end

function printtitles(yplots,nplot,fsize,analysis)
%function to print axis titles

if strcmp(analysis,'sing')
    if nplot == 1
        title('Mean','FontSize',fsize);
    elseif nplot == 2
        title('Between-Person Variance','FontSize',fsize);
    elseif nplot == 3
        title('Within-Person Variance','FontSize',fsize);
    end
    
    if (yplots * 3 - 2) <= nplot
        xlabel('Number of Samples','FontSize',fsize);
    end
elseif strcmp(analysis,'trt')
    
    switch nplot
        case 1
            title('Mean','FontSize',fsize);
        case 2
            title({'Between-Person','Variance'},'FontSize',fsize);
        case 3
            title({'Between-Occasion','Variance'},'FontSize',fsize);
        case 4
            title({'Between-Trial','Variance'},'FontSize',fsize);
        case 5
            title({'Trial x Person','Variance'},'FontSize',fsize);
        case 6
            title({'Occasion x Person','Variance'},'FontSize',fsize);
        case 7
            title({'Trial x Occasion','Variance'},'FontSize',fsize);
        case 8
            title({'Error','Variance'},'FontSize',fsize);
    end
    
    if (yplots * 8 - 7) <= nplot
        xlabel({'Number','of Samples'},'FontSize',fsize);
    end
end
end
