classdef TestGammaTwoFacetMeanWithholding < PsyRATTestBase
    %TESTGAMMATWOFACETMEANWITHHOLDING Gamma analyses 14, 25 and 27 print "Withheld" for the
    %posterior mean of every variance, SD and SEM in the unit of the scores (decision of
    %2026-12-23). The response scale is the exponential of squared log-scale SDs, and these
    %SDs have half-t priors, so the means are infinite. The intervals stay, and so do the
    %means of G, D, the ICCs, sigma(0), nu(0) and the log-scale parameters. Summaries and
    %returned tables hold NaN, except the group table of analysis 25, whose cells are text;
    %windows and files show the word.
    %
    %The fixtures are made-up draws. Nothing is fitted.

    methods (Test)

        function theNoticeCoversTheFiveCrossedDesignsUnderGammaOnly(t)
            designs = {'trt',5; 'trt_diff',10; 'ic_dynrel_trt',14; 'trt_sserrvar',25; ...
                'ic_dynrel_sserrvar_trt',27};
            for k = 1:size(designs,1)
                rel = struct('analysis',designs{k,1},'family','gamma');
                t.verifyEqual(psyrat_gamma_trt_mean_notice(rel), sprintf( ...
                    'Withheld: these Gamma %d posterior means are infinite.',designs{k,2}));
                rel.family = 'gaussian';
                t.verifyEmpty(psyrat_gamma_trt_mean_notice(rel),designs{k,1});
            end
            %One session, bounded priors (15, 16, 18) or a rule of its own (29)
            for other = {'ic','ic_sserrvar','ic_diff','ic_dynrel','ic_dynrel_sserrvar', ...
                    'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt', ...
                    'ic_diff_dynrel_trt_rescor','ic_dodiff_dynrel_sserrvar_trt'}
                t.verifyEmpty(psyrat_gamma_trt_mean_notice( ...
                    struct('analysis',other{1},'family','gamma')),other{1});
            end
        end

        function analysis25KeepsItsIntervalsAndCoefficients(t)
            %The same draws under the Gaussian label show the means, so everything that
            %is not withheld has to be equal to that summary.
            held = {'sem_pt','ss_errvar','bp_var','pop_errvar'};
            tail = @(x) extractAfter(x,'CI');
            for definition = 1:3
                for kind = 1:2
                    g = localStatic('gamma',kind,definition);
                    n = localStatic('gaussian',kind,definition);
                    t.verifySubstring(g.relsummary.component_mean_notice,'Gamma 25');
                    t.verifyFalse(isfield(n.relsummary,'component_mean_notice'));
                    a = g.relsummary.group.event.ssrel_table;
                    b = n.relsummary.group.event.ssrel_table;
                    t.verifyTrue(all(isnan(a{:,held}),'all'));
                    t.verifyTrue(all(b{:,held} > 0,'all'));
                    t.verifyEqual(removevars(a,held),removevars(b,held));
                    V = psyrat_variancet('psyrat_data',g,'gui',0);
                    W = psyrat_variancet('psyrat_data',n,'gui',0);
                    t.verifyEqual(V.Properties.VariableNames,W.Properties.VariableNames);
                    for column = 2:4                    %the two SDs and the SEM
                        [x,y] = deal(V{1,column}{1},W{1,column}{1});
                        t.verifyTrue(startsWith(x,'Withheld CI ['),x);
                        t.verifyEqual(tail(x),tail(y));
                    end
                    t.verifyEqual(V(:,[1 5]),W(:,[1 5]));   %label and ICC
                end
            end
        end

        function analysis25PrintsTheLimitsThatItPrintedBefore(t)
            %Few draws that lie far apart. There exp(quantile(log SD)), which this table has
            %always shown as the limit of the within-person SD, differs from the quantile of
            %the SD. Also a 100% interval (the smallest and the largest draw) and two groups.
            for width = [.8 1]
                for pd = {PsyRATTestDataFactory.makeTRTSSErrRelData(), ...
                        PsyRATTestDataFactory.makeTRTSSErrRelDataMultiGroup()}
                    far = pd{1}.rel.out.pop_sdlog;
                    far = far + linspace(-2,2,size(far,1))';
                    pd{1}.rel.out.pop_sdlog = far;
                    t.assertGreaterThan(quantile(exp(far(:,1)),.9) - exp(quantile(far(:,1),.9)),.02);
                    V = psyrat_variancet('psyrat_data',localStatic('gamma',1,3,pd{1},width),'gui',0);
                    W = psyrat_variancet('psyrat_data',localStatic('gaussian',1,3,pd{1},width),'gui',0);
                    t.assertSize(V,[size(far,2) 5]);
                    t.verifyEqual(V{:,2:4},regexprep(W{:,2:4},'^\s*\S+ CI','Withheld CI'));
                    t.verifyEqual(V(:,[1 5]),W(:,[1 5]));
                end
            end
        end

        function analysis25WindowAndFilesShowTheWord(t)
            folder = localSaveFolder(t);
            g = localStatic('gamma',1,3);
            n = localStatic('gaussian',1,3);
            file = @(name) fullfile(folder,name);
            for pd = {g,n; 'gamma','gaussian'}
                close(findall(groot,'Type','figure','Tag','psyrat_output'));
                psyrat_variancet('psyrat_data',pd{1},'gui',1);
                fig = findall(groot,'Type','figure','Tag','psyrat_output');
                t.assertNumElements(fig,1);
                localPress(t,fig,'Group-Level',file([pd{2} '-group.csv']));
                localPress(t,fig,'Save Subject',file([pd{2} '-subject.csv']));
                if strcmp(pd{2},'gamma')
                    tab = findobj(fig,'Type','uitable');
                    t.verifyTrue(all(startsWith(string(tab.Data(1,2:4)),'Withheld CI [')));
                    words = string(get(findall(fig,'Style','text'),'String'));
                    t.verifyTrue(any(contains(words,'these Gamma 25')));
                end
            end
            group = string(fileread(file('gamma-group.csv')));
            t.verifyEqual(count(group,'Withheld CI ['),3);
            t.verifySubstring(char(group),'these Gamma 25');

            %participant file: the two means become the word, all else is unchanged
            a = localParticipantRows(file('gamma-subject.csv'));
            b = localParticipantRows(file('gaussian-subject.csv'));
            t.assertSize(b,[3 13]);
            t.verifySubstring(fileread(file('gamma-subject.csv')),'these Gamma 25');
            t.verifyTrue(all(~isnan(double(b(:,[10 13]))),'all'));
            b(:,[10 13]) = "Withheld";                  %SEM and Error Variance
            t.verifyEqual(a,b);

            %report: NaN in the returned table, the word in the file
            for ext = {'.csv','.xlsx'}
                out = fullfile(folder,['report' ext{1}(2:end)]);
                R = psyrat_report(g,'outdir',out,'format',ext{1});
                t.assertNumElements(R.files,2);
                localVerifyReasonWhereWithheld(t,R.files,g.rel,['analysis 25, ' ext{1}]);
                t.verifyTrue(all(isnan(R.tables.sscoeffs{:,{'sem_pt','ss_errvar'}}),'all'));
                [names,cells,head] = localTable(R.files{contains(R.files,'_sscoeffs')},'Group');
                t.verifyTrue(any(contains(head,'these Gamma 25')));
                for name = {'sem_pt','ss_errvar'}
                    t.verifyEqual(cells(:,strcmp(names,name{1})),repmat({'Withheld'},3,1));
                end
                for name = {'dep_pt','icc_pt','sem_ll','sem_ul'}
                    t.verifyEqual(cell2mat(cells(:,strcmp(names,name{1}))), ...
                        R.tables.sscoeffs.(name{1}),'RelTol',1e-12);
                end
            end

            %a summary that an earlier version stored with the two averages
            old = g;
            old.relsummary.group.event.ssrel_table{:,{'sem_pt','ss_errvar'}} = 7.5;
            R = psyrat_report(old,'outdir',fullfile(folder,'old'),'format','.csv');
            t.verifyTrue(all(isnan(R.tables.sscoeffs{:,{'sem_pt','ss_errvar'}}),'all'));
            text = fileread(R.files{contains(R.files,'_sscoeffs')});
            t.verifyEqual(count(string(text),'Withheld'),1 + 6);   %the sentence and six cells
            t.verifyEmpty(strfind(text,'7.5'));
            close(findall(groot,'Type','figure','Tag','psyrat_output'));
            psyrat_variancet('psyrat_data',old,'gui',1);
            fig = findall(groot,'Type','figure','Tag','psyrat_output');
            localPress(t,fig,'Save Subject',file('old-subject.csv'));
            t.verifyEqual(localParticipantRows(file('old-subject.csv')),a);
        end

        function dynamicSummariesWithholdTheVarianceRowsOnly(t)
            for number = [14 27]
                for scale = 1:2
                    pd = localDynamic(number,scale);
                    marginal = [];
                    for target = {'population_marginal','typical_person'}
                        s = psyrat_dynrel_summary(pd.rel,'CI',.8,'surface_target',target{1},'ngrid',5);
                        label = sprintf('analysis %d, gammascale %d, %s',number,scale,target{1});
                        t.verifySubstring(s.component_mean_notice,sprintf('Gamma %d',number));
                        T = s.strata.varcomp;
                        held = startsWith(string(T.symbol),'sigma^2');
                        t.verifyEqual(nnz(held),7,label);
                        t.verifyTrue(all(isnan(T.estimate(held))),label);
                        t.verifyTrue(all(isfinite(T.estimate(~held))),label);
                        t.verifyTrue(any(ismember(string(T.symbol(~held)),["sigma(0)" "nu(0)"])),label);
                        t.verifyTrue(all(isnan(s.strata.sige_pt(:))),label);
                        limits = [T.ci_lower(held) T.ci_upper(held)];
                        if isempty(marginal)
                            marginal = limits;
                            t.verifyEqual(limits,quantile(localComponents(pd.rel.out,scale),[.1 .9])', ...
                                'RelTol',1e-12,label);
                        else                        %only the residual row follows the target
                            t.verifyEqual(limits(1:6,:),marginal(1:6,:),label);
                            t.verifyTrue(all(limits(7,:) > 0),label);
                        end
                        t.verifyTrue(all(isfinite(s.strata.D.pt)) && all(isfinite(s.strata.G.pt)),label);
                        P = s.strata.ssrel_table;
                        t.verifyEqual(isempty(P),number == 14,label);
                        if ~isempty(P)
                            t.verifyTrue(all(isnan(P{:,{'sem_gen_pt','sem_dep_pt'}}),'all'),label);
                            kept = {'gen_pt','dep_pt','sem_gen_ll','sem_gen_ul','sem_dep_ll','sem_dep_ul'};
                            t.verifyTrue(all(isfinite(P{:,kept}),'all'),label);
                            t.verifyTrue(all(P.sem_gen_ll < P.sem_gen_ul & P.sem_dep_ll < P.sem_dep_ul),label);
                        end
                    end
                end
            end
        end

        function dynamicWindowAndFilesShowTheWord(t)
            folder = localSaveFolder(t);
            for number = [14 27]
                for scale = 1:2
                    pd = localDynamic(number,scale);
                    label = sprintf('analysis %d, gammascale %d',number,scale);
                    fig = localViewer(t,pd);
                    data = localComponentWindow(t,fig,sprintf('these Gamma %d',number));
                    held = startsWith(string(data(:,3)),'sigma^2');
                    t.verifyEqual(data(held,4),repmat({'Withheld'},7,1),label);
                    t.verifyTrue(all(cellfun(@(x) isnumeric(x) && isfinite(x),data(~held,4))),label);
                    t.verifyTrue(all(cellfun(@(x) isnumeric(x) && isfinite(x),data(:,5:6)),'all'),label);
                    for ext = {'.csv','.xlsx'}
                        out = fullfile(folder,sprintf('report-%d-%d-%s',number,scale,ext{1}(2:end)));
                        R = psyrat_report(pd,'outdir',out,'format',ext{1});
                        t.assertNumElements(R.files,2 + (number == 27),label);   %surface, components, participants
                        localVerifyReasonWhereWithheld(t,R.files,pd.rel,[label ', report ' ext{1}]);
                        T = R.tables.varcomp;
                        t.verifyEqual(isnan(T.estimate),startsWith(string(T.symbol),'sigma^2'),label);
                        localVerifyComponents(t,R.files{contains(R.files,'_varcomp')},T,[label ', report ' ext{1}]);
                        file = fullfile(folder,sprintf('components-%d-%d%s',number,scale,ext{1}));
                        localPress(t,fig,'Save variance table',file);
                        localVerifyComponents(t,file,T,[label ', viewer ' ext{1}]);
                        if number == 27
                            file = fullfile(folder,sprintf('participants-%d-%d%s',number,scale,ext{1}));
                            localPress(t,fig,'Save per-participant table',file);
                            localVerifyParticipants(t,file,[label ', viewer ' ext{1}]);
                            localVerifyParticipants(t,R.files{contains(R.files,'_ssrel')},[label ', report ' ext{1}]);
                        end
                    end
                    close(fig);
                end
            end
        end

        function otherDynamicResultsKeepTheirMeans(t)
            %Gaussian 14 and 27, and Gamma 26 with one session
            others = {PsyRATTestDataFactory.makeDynrelTrtSummaryData(), ...
                PsyRATTestDataFactory.makeDynrelSubjNondiffTrtSummaryData(), ...
                PsyRATTestDataFactory.makeGammaLsDynrelSubjNondiffSummaryData()};
            for k = 1:numel(others)
                s = psyrat_dynrel_summary(others{k}.rel,'ngrid',5);
                t.verifyFalse(isfield(s,'component_mean_notice'));
                t.verifyTrue(all(isfinite(s.strata(1).varcomp.estimate)));
                t.verifyTrue(all(isfinite(s.strata(1).sige_pt(:))));
                if ~isempty(s.strata(1).ssrel_table)
                    t.verifyTrue(all(isfinite(s.strata(1).ssrel_table{:,{'sem_gen_pt','sem_dep_pt'}}),'all'));
                end
                T = psyrat_dynrel_varcomp_concat(s);
                t.verifyEqual(psyrat_gamma_withheld_text(others{k}.rel,T),T);
                fig = localViewer(t,others{k});
                data = localComponentWindow(t,fig,'');
                t.verifyTrue(all(cellfun(@isnumeric,data(:,4:6)),'all'));
                close(fig);
            end
        end
    end
end

% ---------- fixtures ------------------------------------------------------------------

function pd = localStatic(family,kind,definition,pd,width)
%Analysis 25 summarized under one family label, by default from the shared made-up draws
%with one group and an 80% interval.
if nargin < 4
    pd = PsyRATTestDataFactory.makeTRTSSErrRelData();
    width = .8;
end
pd.rel.family = family;
pd.rel.nchains = 2;
pd.rel.niter = 4;
pd.rel.filename = 'mean_withholding_25';
pd.proc = struct('savename','mean_withholding_25.psyrat');
pd.ver = 'test';
pd = psyrat_relsummary('psyrat_data',pd,'analysis','trt_sserr','gcoeff',kind, ...
    'reltype',definition,'depcutoff',.1,'meascutoff',2,'depcentmeas',1,'CI',width);
end

function pd = localDynamic(number,scale)
%Analysis 14 or 27 in the log-nu form (scale 1) or the location-scale form (scale 2), with
%draws that differ from one another.
pd = PsyRATTestDataFactory.makeGammaDynrelSubjNondiffTrtSummaryData();
o = pd.rel.out;
step = linspace(0,.2,numel(o.mu))';
o.mu = o.mu + step;
o.sig_occ = o.sig_occ + step;
o.sig_trlxid = o.sig_trlxid + step(end:-1:1);
o.gro_sds = {num2cell([.4 + step, .3 + step(end:-1:1)])};
if scale == 2
    o.pop_sdlog = log(1.5) + step;
    o.b_sigma = o.b_nu;
    o.ind_sdlog = {num2cell([.2 -.1 .1] + step)};
    o = rmfield(o,{'pop_lognu','b_nu','ind_bs','ind_nu'});
else
    o.pop_lognu = o.pop_lognu + step;
end
if number == 14
    pd.rel.analysis = 'ic_dynrel_trt';
    o = rmfield(o,intersect(fieldnames(o),{'ind_bs','ind_nu','ind_sdlog','ssinfo'}));
end
pd.rel.gammascale = scale;
pd.rel.out = o;
end

function draws = localComponents(o,scale)
%The seven observed-score variances at z = 0, one column per row of the component table.
gro = cell2mat(o.gro_sds{1});
chol = cell2mat(o.chol_corrmat{1});
if scale == 2
    vc = psyrat_gamma_varcomps_trt_ls(o.mu,gro(:,1),o.sig_occ,o.sig_trl,o.sig_occxid, ...
        o.sig_trlxid,o.sig_trlxocc,o.pop_sdlog,gro(:,2));
else
    vc = psyrat_gamma_varcomps_trt(o.mu,gro(:,1),o.sig_occ,o.sig_trl,o.sig_occxid, ...
        o.sig_trlxid,o.sig_trlxocc,exp(o.pop_lognu),gro(:,2),chol(:,2,1).*gro(:,1).*gro(:,2));
end
draws = [vc.sigma_p2 vc.sigma_o2 vc.sigma_t2 vc.sigma_pt2 vc.sigma_po2 vc.sigma_ot2 vc.sigma_res2];
end

% ---------- windows and files ---------------------------------------------------------

function fig = localViewer(t,pd)
name = 'Dynamic Reliability: View Results';
close(findall(groot,'Type','figure','Name',name));
psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
fig = findall(groot,'Type','figure','Name',name);
t.assertNumElements(fig,1);
end

function data = localComponentWindow(t,fig,words)
%Open the component window, compare its note with WORDS and return the cells of its table.
close(findall(groot,'Type','figure','Tag','psyrat_output'));
localPress(t,fig,'Show variance components','');
win = findall(groot,'Type','figure','Tag','psyrat_output');
t.assertNumElements(win,1);
note = findall(win,'Tag','psyrat_dynrel_varcomp_note');
if isempty(words)
    t.verifyEmpty(note);
else
    t.assertNumElements(note,1);
    t.verifySubstring(strjoin(string(note.String)),words);
end
tab = findall(win,'Tag','psyrat_dynrel_varcomp_table');
data = tab.Data;
close(win);
end

function localVerifyReasonWhereWithheld(t,files,rel,label)
%A report file says why averages are withheld exactly when it holds such an average.
for k = 1:numel(files)
    if endsWith(files{k},'.csv')
        C = readcell(files{k},'Delimiter',',');
    else
        C = readcell(files{k});
    end
    words = string(C(cellfun(@ischar,C)));
    t.verifyEqual(any(contains(words,psyrat_gamma_trt_mean_notice(rel))), ...
        any(words == "Withheld" | startsWith(words,"Withheld CI")),[label ': ' files{k}]);
end
end

function localVerifyComponents(t,file,T,label)
%The file gives the reason and holds the numbers of table T, and the word where T holds NaN.
[names,cells,head] = localTable(file,'stratum');
t.verifyTrue(any(contains(head,'these Gamma')),label);
held = startsWith(string(cells(:,strcmp(names,'symbol'))),'sigma^2');
estimate = cells(:,strcmp(names,'estimate'));
t.verifyEqual(estimate(held),repmat({'Withheld'},7,1),label);
t.verifyEqual(cell2mat(estimate(~held)),T.estimate(~held),'RelTol',1e-12,label);
for limit = {'ci_lower','ci_upper'}
    t.verifyEqual(cell2mat(cells(:,strcmp(names,limit{1}))),T.(limit{1}),'RelTol',1e-12,label);
end
end

function localVerifyParticipants(t,file,label)
[names,cells,head] = localTable(file,'stratum');
t.verifyTrue(any(contains(head,'these Gamma')),label);
t.assertSize(cells,[3 numel(names)],label);
word = cells(:,ismember(names,{'sem_gen_pt','sem_dep_pt'}));
t.verifyEqual(word,repmat({'Withheld'},3,2),label);
numbers = cells(:,ismember(names,{'gen_pt','dep_pt','sem_gen_ll','sem_gen_ul','sem_dep_ll','sem_dep_ul'}));
t.verifyTrue(all(cellfun(@(x) isnumeric(x) && isfinite(x),numbers),'all'),label);
end

function [names,cells,head] = localTable(file,first)
%The table of an export, and the lines of text above it. FIRST is the name of its first column.
if endsWith(file,'.csv')
    C = readcell(file,'Delimiter',',');
else
    C = readcell(file);
end
top = find(cellfun(@(x) ischar(x) && strcmp(x,first),C(:,1)),1);
head = C(1:top-1,1);
head = string(head(cellfun(@ischar,head)));
names = C(top,:);
wide = cellfun(@ischar,names);
names = names(wide);
cells = C(top+1:end,wide);
end

function rows = localParticipantRows(file)
%The participant rows of the viewer's subject file, one string per field.
lines = readlines(file,'EmptyLineRule','skip');
top = find(startsWith(lines,'ID,'),1);
rows = split(lines(top+1:end),',');
end

function folder = localSaveFolder(t)
%A folder that also answers the save dialog with the name in a global variable.
folder = tempname;
mkdir(folder);
t.addTeardown(@() rmdir(folder,'s'));
fid = fopen(fullfile(folder,'uiputfile.m'),'w');
fprintf(fid,'%s\n','function [name,folder,idx] = uiputfile(varargin)', ...
    'global PSYRAT_HELD_SAVE', '[folder,n,e] = fileparts(PSYRAT_HELD_SAVE);', ...
    'name = [n e]; folder = [folder filesep]; idx = 1;', 'end');
fclose(fid);
addpath(folder,'-begin');
rehash;
t.addTeardown(@() rmpath(folder));
end

function localPress(t,fig,label,file)
%Press the button whose label contains LABEL; FILE answers its save dialog.
global PSYRAT_HELD_SAVE
PSYRAT_HELD_SAVE = char(file);
buttons = findall(fig,'Style','pushbutton');
hit = buttons(arrayfun(@(b) contains(strjoin(string(b.String)),label),buttons));
t.assertNumElements(hit,1,label);
cb = hit.Callback;
if iscell(cb)
    feval(cb{1},hit,[],cb{2:end});
else
    cb(hit,[]);
end
end
