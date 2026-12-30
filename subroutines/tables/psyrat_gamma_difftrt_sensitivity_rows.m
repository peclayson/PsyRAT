function D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel,check,marks,qual)
%PSYRAT_GAMMA_DIFFTRT_SENSITIVITY_ROWS The prior-sensitivity table of Gamma 15/16 as cells and header lines.
%
%  D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s)
%  D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel)
%  D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel,check)
%  D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel,check,marks)
%  D = psyrat_gamma_difftrt_sensitivity_rows(T,REL,s,sel,check,marks,qual)
%
%WHAT THIS IS FOR. psyrat_gamma_difftrt_sensitivity_table returns, for one
%stratum and one selection, a struct T with seven prior rows (the fitted
%occasion-SD prior and six alternatives) of fifteen cells each, every cell a
%posterior mean with the two endpoints of its equal-tailed interval, plus
%availability flags, reasons and diagnostics. This function turns that struct
%into the words and numbers a person reads. It is the ONE place where that
%happens: the viewer's on-screen window, the viewer's XLSX/CSV export and
%psyrat_report all call it, so the screen and the files cannot say different
%things. It computes nothing statistical and never refits; it only reads T
%(and, for the header, the stored records of REL).
%
%INPUTS
%  T    the output of psyrat_gamma_difftrt_sensitivity_table (any status).
%  REL  the result (psyrat_data.rel), read only: the stratum label, the
%       fitted occasion count and the stored fit qualification.
%  s    the stratum index.
%  sel  optional: the selection the caller displays (CI, obs, nocc,
%       surface_target, reltype), used only for the fit-qualification line
%       (psyrat_gamma_difftrt_gate_lines). [] means the default selection.
%  check optional: the stored-record check of the fit qualification
%       (psyrat_gamma_difftrt_qualification('stored_record_check',REL)),
%       passed on to psyrat_gamma_difftrt_gate_lines so that a caller that
%       formats several strata hashes the summary code once. [] computes it.
%  marks optional (second review of 999267d, finding 9): the
%       Q.mean_not_certified of psyrat_gamma_difftrt_gate_lines for the same
%       selection, the record the caller marks its variance table with. A
%       cell of the FITTED-PRIOR row (or of an alternative row equal to the
%       fitted prior, which shows the same posterior mean) whose quantity
%       names a variance
%       component the gate marked shows the same posterior mean as the
%       marked variance-table row (row 1 is the main table, bit for bit), so
%       it carries the same note, in the variance table's words: appended to
%       its Status ("shown (fitted prior); mean not certified (k = 0.73)")
%       and to its by-prior cell, and one header line of the stratum names
%       those cells. The quantity is matched through the policy's gated_name
%       (MARKS OF THE FITTED POSTERIOR MEANS, below). The numbers, including
%       the interval endpoints, are not touched. Omitted, [], not known for
%       the selection, or naming no quantity of this table: the output is
%       exactly as without it.
%  qual optional (second review of 0ca2128, finding 4): the output Q of
%       psyrat_gamma_difftrt_gate_lines for the same selection when the
%       caller holds a gate evaluated for it ('evaluated'), whose marks it
%       passes as MARKS. The header's fit-qualification lines are then
%       taken from it, so that the rows, their marks and the qualification
%       text describe one verdict. Omitted or []: the stored record, as
%       before.
%
%SEVEN ROWS, ALWAYS. The rows are those of T.rows. A computed table that
%holds fewer rows than the policy lists priors (P.sensitivity.
%alternative_priors plus the fitted prior) is MALFORMED: it is padded from
%the policy's prior list, every cell of a missing row reads "not shown (row
%missing from the table)", and the status line says the table is malformed.
%
%TWO LAYOUTS OF THE SAME CELLS.
%  BY PRIOR (D.wide, D.wide_headers), the on-screen default: seven rows, one
%  per prior, and one column per quantity holding "mean [lower, upper]" at
%  four decimals (the viewer's rounding) or the words of an unavailable cell
%  with its reason codes, then the row status, the Kish fraction and the
%  weight k.
%  BY CELL (D.data, D.screen, D.table), the second on-screen layout and the
%  only export layout; described next.
%
%THE LONG LAYOUT. One line per prior row and quantity, so 7 x 15 = 105 lines per
%stratum, in the order of T.rows and of the policy's quantity list. EVERY row
%and EVERY cell gets its line whatever its status: no prior row is ever
%dropped. Columns (the export header names; the screen uses the readable
%names in D.headers):
%  Stratum       the stratum label
%  PriorRow      1 for the fitted prior, 2 to 7 for the alternatives
%  Prior         the prior's label ("(fitted)" added to row 1)
%  Quantity      the policy's name of the quantity (G.CE, D.CES, SEMd.CS, ...)
%  Description   the same in words
%  Mean, CILower, CIUpper
%                the posterior mean and the interval endpoints when the cell
%                may be shown; WORDS otherwise, never a blank and never a
%                number (see below)
%  Status        why the line shows what it shows
%  Reason        the machine-readable reason codes ('' for a shown cell)
%  KishFraction, WeightK
%                the row's weight diagnostics (Kish effective sample size as
%                a fraction of the draws, and the estimated Pareto k of the
%                importance weights); words when not computed
%  MCSE, ESSLower, ESSUpper, InfluenceK
%                the cell's diagnostics: Monte Carlo standard error of the
%                weighted mean, effective sample size at each interval
%                endpoint, and the k of the influence values. They are kept
%                for an unavailable cell too: they are the evidence for its
%                reason.
%
%WHAT A LINE SAYS, by the table's status:
%  completed, test_override (a table was computed)
%    fitted row, cell available       numbers; Status "shown (fitted prior)";
%                                     the cell's and the row's reason codes,
%                                     if any, in Reason as "diagnostics only:
%                                     <codes>" (they hide nothing: the fitted
%                                     row is the main table)
%    alternative row, cell available  numbers; Status "shown"
%    alternative row, cell unavailable
%                                     "not estimable by reweighting" in the
%                                     three value columns; Status "cell not
%                                     estimable by reweighting"; the cell's
%                                     reason codes. The other cells of the row
%                                     are not touched: each says its own state.
%    alternative row unavailable      "not estimable by reweighting" in every
%                                     cell; Status "row not estimable by
%                                     reweighting"; Reason "row: <codes>"
%    fitted row, cell unavailable     "not available" (the fitted row is the
%                                     main table; "not estimable by
%                                     reweighting" would be false of it)
%    A test_override table is marked "TEST OVERRIDE" in the header and at the
%    start of every Status cell.
%  any other status (record_missing, record_stale, not_applicable,
%  unavailable, bad_selection)
%    every line reads "not shown (<status in words>)" in the three value
%    columns, and the table's own reasons in Reason. No number of such a table
%    is presented, even where T holds one.
%A shown alternative cell passed the reweighting checks of its row and of
%itself. That is a statement about the precision of the reweighted estimate.
%It is NOT a qualification of the fit, and the header says so.
%
%MARKS OF THE FITTED POSTERIOR MEANS (second review of 999267d, finding 9).
%Owner ruling 1 of 2026-11-20 marks the posterior MEAN of a gated quantity
%whose tail k is 0.5 or more, or not estimable, as not certified. Three
%quantities of this table are gated quantities of the fit: the occasion
%components occasion.event1, occasion.event2 and occasion.difference, whose
%gated names (P.sensitivity.quantities, gated_name) are the variance-table
%rows varcomp.sigma^2_o,1(0), varcomp.sigma^2_o,2(0) and
%varcomp.sigma^2_o_delta(0). The coefficients are bounded (the tail-k rule
%does not apply to them) and the SEMs have no gated twin, so neither can be
%marked. NOT A SECOND MAPPING: the marks are made by
%psyrat_gamma_difftrt_mark_table, the function that marks the variance table,
%on a small table of the twins' variance-table symbols, so the words follow
%its states ("mean not certified" only for a qualified run, "mean crossed the
%tail-k rule" otherwise) and a record under EARLIER summary code marks
%nothing here, as there. The fitted-prior row is marked, and so is an
%alternative row equal to the fitted prior (identical_to_fitted; its Prior
%column says "same as the fitted prior"): the table gives it unit weights
%and the stored draws, so it shows the very same posterior mean, not a
%reweighted one, and a marked mean may not appear unmarked anywhere on a
%carrier (coordinator's decision on finding 9). Reweighted cells are not
%marked: the policy states that the ruling does not reach them (the cell
%availability of the alternative rows is its own rule).
%
%OUTPUT, scalar struct D:
%  D.status        T.status, or 'unavailable' when T is unreadable
%  D.columns       1-by-16 cellstr, the export column names (valid MATLAB
%                  names)
%  D.headers       1-by-16 cellstr, the same names in words, for the screen
%  D.data          N-by-16 cell, full precision; numbers are finite doubles,
%                  everything else is text
%  D.screen        D.data with every number rounded to four decimals, the
%                  rounding the viewer's other tables use on screen
%  D.table         D.data as a MATLAB table (PriorRow numeric, every other
%                  column a cell column so that strata stack with vertcat)
%  D.head_common   header lines that do not depend on the stratum
%  D.head_stratum  header lines of this stratum (status, selection, fitted
%                  occasion count, record provenance, fit qualification of
%                  the stratum, and the meaning of every reason code used)
%  D.head          [head_common; head_stratum]
%  D.wide          7-by-(2+15+3) cell, the by-prior layout (text cells,
%                  PriorRow numeric, Kish fraction and weight k rounded to
%                  four decimals or words)
%  D.wide_headers  its column names: Row, Prior, the 15 quantity names, Row
%                  status, Kish fraction, Weight k
%  D.nmissing      the number of prior rows missing from a computed table
%                  (0 for a well-formed one)
%The fit-qualification lines of the header give the verdict of the RUN
%first and then the stratum's own line, so that a stratum whose gate passed
%in a run that is not qualified is never read as a pass.
%
%NEVER THROWS. A T that cannot be read gives 'unavailable' lines for every
%row the policy lists.
%
%Base MATLAB only. No random numbers, no state between calls, no file I/O.
%
% See also PSYRAT_GAMMA_DIFFTRT_SENSITIVITY_TABLE, PSYRAT_GAMMA_DIFFTRT_GATE_LINES,
% PSYRAT_STARTVIEW_DYNREL, PSYRAT_REPORT.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 4
    sel = [];
end
if nargin < 5
    check = [];
end
if nargin < 6
    marks = [];
end
if nargin < 7
    qual = [];
end
try
    D = local_build(T,REL,s,sel,check,marks,qual);
catch err
    %A formatter error must not cost the rows: rebuild every line as
    %unavailable, with the error as the reason.
    bad = struct('status','unavailable','reasons',{{['building_block_error:sensitivity_rows:' ...
        local_id(err)]}},'rows',[],'quantities',[],'selection',[]);
    try
        D = local_build(bad,REL,s,[],check,[],[]);
    catch
        D = local_minimal(local_id(err));
    end
end
end

% =========================================================================
function D = local_build(T,REL,s,sel,check,marks,qual)
P = [];
try
    P = psyrat_gamma_difftrt_policy();
catch
    P = [];
end
if ~(isstruct(T) && isscalar(T))
    T = struct('status','unavailable','reasons',{{'table_unreadable'}});
end
status = local_text(local_get(T,'status','unavailable'));
if isempty(status)
    status = 'unavailable';
end
treasons = local_cellstr(local_get(T,'reasons',{}));
computed = any(strcmp(status,{'completed','test_override'}));
override = strcmp(status,'test_override');

%---- the rows and the quantities ------------------------------------------
rows = local_get(T,'rows',[]);
if ~isstruct(rows)
    rows = [];
end
[qnames,qtext] = local_quantities(T,P);
nq = numel(qnames);
labels = local_row_labels(rows,P);
%m4: seven rows always. A computed table with fewer rows than the policy
%lists priors is padded from the policy's list; its missing rows say so.
policy_labels = local_row_labels([],P);
absentrow = false(1,numel(labels));
if numel(labels) < numel(policy_labels)
    n0 = numel(labels);
    labels = [labels policy_labels(n0+1:end)];
    absentrow = [false(1,n0) repmat(computed,1,numel(policy_labels) - n0)];
end
nmissing = nnz(absentrow);
nr = numel(labels);
slabel = local_stratum_label(REL,s);
%(finding 9) the note of each quantity whose fitted posterior mean the gate
%marked in this stratum ('' for every other quantity), the variance table's
%line that names them, and their variance-table symbols (local_marks)
[mnote,mline,msym] = local_marks(marks,slabel,qnames,P);
marked = false(1,nq);             %the quantities whose fitted cell got a mark

%---- the lines --------------------------------------------------------------
columns = {'Stratum','PriorRow','Prior','Quantity','Description','Mean','CILower', ...
    'CIUpper','Status','Reason','KishFraction','WeightK','MCSE','ESSLower', ...
    'ESSUpper','InfluenceK'};
headers = {'Stratum','Row','Prior','Quantity','Description','Mean','CI lower', ...
    'CI upper','Status','Reason','Kish fraction','Weight k','MCSE','ESS lower', ...
    'ESS upper','Influence k'};
data = cell(nr*nq,numel(columns));
notcomputed = 'not computed';
statuswords = local_status_words(status);
wide = cell(nr,2 + nq + 3);       %the by-prior layout (header, TWO LAYOUTS)
codes = {};                       %every reason code used, for the legend
if ~computed
    codes = treasons;
end
iline = 0;
for j = 1:nr
    r = struct();
    if ~isempty(rows) && numel(rows) >= j
        r = rows(j);
    end
    fitted = strcmp(local_text(local_get(r,'role','')),'fitted') || (j == 1 && isempty(rows));
    prior = labels{j};
    %(finding 9) a row that shows the fitted posterior itself: row 1, or an
    %alternative equal to the fitted prior (header, MARKS OF THE FITTED
    %POSTERIOR MEANS)
    samepost = fitted || isequal(local_get(r,'identical_to_fitted',false),true);
    if fitted
        prior = [prior ' (fitted)'];
    elseif isequal(local_get(r,'identical_to_fitted',false),true)
        prior = [prior ' (same as the fitted prior)'];
    end
    %row diagnostics
    if computed
        kish = local_num_or(local_get(r,'kish_fraction',NaN),notcomputed);
        wk = local_get(r,'weight_khat',NaN);
        if fitted && ~local_finite(wk)
            wk = 'not applicable (fitted prior, unit weights)';
        else
            wk = local_num_or(wk,notcomputed);
        end
    else
        kish = notcomputed;
        wk = notcomputed;
    end
    rowok = computed && ~absentrow(j) && isequal(local_get(r,'available',false),true);
    rreasons = local_cellstr(local_get(r,'reasons',{}));
    cells = local_get(r,'cells',[]);
    if ~isstruct(cells)
        cells = [];
    end
    if rowok && numel(cells) < nq
        %an available row without its cells: say so rather than drop them
        rowok = false;
        rreasons = [rreasons {'cells_missing'}]; %#ok<AGROW>
    end
    for c = 1:nq
        iline = iline + 1;
        v = cell(1,3);
        mc = notcomputed; el = notcomputed; eu = notcomputed; ik = notcomputed;
        wcell = '';                   %the by-prior text of this cell
        if ~computed
            %no table: the status in words, the table's reasons
            v(:) = {['not shown (' statuswords ')']};
            st = ['not shown: ' statuswords];
            why = strjoin(treasons,'; ');
            wcell = v{1};
        elseif absentrow(j)
            %m4: a row the policy lists and the computed table does not hold
            v(:) = {'not shown (row missing from the table)'};
            st = 'row missing from the table';
            why = 'row_missing_from_table';
            codes = [codes {why}]; %#ok<AGROW>
            kish = notcomputed;
            wk = notcomputed;
            wcell = v{1};
        elseif ~rowok
            if fitted
                v(:) = {'not available'};
                st = 'row not available';
            else
                v(:) = {'not estimable by reweighting'};
                st = 'row not estimable by reweighting';
            end
            why = ['row: ' strjoin(rreasons,'; ')];
            codes = [codes rreasons]; %#ok<AGROW>
            mc = 'not computed (row unavailable)';
            el = mc; eu = mc; ik = mc;
            wcell = v{1};
        else
            cl = cells(c);
            creasons = local_cellstr(local_get(cl,'reasons',{}));
            printed = local_get(cl,'printed',[NaN NaN NaN]);
            shown = isequal(local_get(cl,'available',false),true) && ...
                isnumeric(printed) && numel(printed) == 3 && all(isfinite(printed(:)));
            if isequal(local_get(cl,'available',false),true) && ~shown
                %a cell flagged available whose numbers are not finite is not
                %shown, with its own reason
                creasons = [creasons {'printed_nonfinite'}]; %#ok<AGROW>
            end
            if shown
                v = num2cell(double(printed(:)'));
                if fitted
                    st = 'shown (fitted prior)';
                    %the fitted row is shown whatever its diagnostics say
                    %(its precision is the gate's verdict); the row's and
                    %the cell's reasons there concern the diagnostics only,
                    %and they are exported as such (m2)
                    dreasons = [rreasons creasons];
                    if isempty(dreasons)
                        why = '';
                    else
                        why = ['diagnostics only: ' strjoin(dreasons,'; ')];
                        codes = [codes dreasons]; %#ok<AGROW>
                    end
                else
                    st = 'shown';
                    why = '';
                end
            else
                if fitted
                    v(:) = {'not available'};
                    st = 'cell not available';
                else
                    v(:) = {'not estimable by reweighting'};
                    st = 'cell not estimable by reweighting';
                end
                why = strjoin(creasons,'; ');
                codes = [codes creasons]; %#ok<AGROW>
                wcell = sprintf('%s (%s)',v{1},why);
            end
            if shown
                wcell = sprintf('%.4f [%.4f, %.4f]',v{1},v{2},v{3});
                if samepost && ~isempty(mnote{c})
                    %(finding 9) the mark of the posterior mean, in the
                    %variance table's words; the numbers stay as they are.
                    %SAMEPOST: the fitted row, or an alternative equal to the
                    %fitted prior (the same posterior; header)
                    st = [st '; ' mnote{c}];
                    wcell = [wcell '; ' mnote{c}];
                    marked(c) = true;
                end
            end
            mc = local_num_or(local_get(cl,'mcse',NaN),notcomputed);
            el = local_num_or(local_get(cl,'ess_lower',NaN),notcomputed);
            eu = local_num_or(local_get(cl,'ess_upper',NaN),notcomputed);
            ik = local_num_or(local_get(cl,'khat_influence',NaN),notcomputed);
        end
        if override
            st = ['TEST OVERRIDE: ' st];
        end
        data(iline,:) = {slabel,j,prior,qnames{c},qtext{c},v{1},v{2},v{3},st,why, ...
            kish,wk,mc,el,eu,ik};
        wide{j,2+c} = wcell;
    end
    %the by-prior row: number, prior, the cells (filled above), row status,
    %Kish fraction and weight k at the screen's rounding
    wide{j,1} = j;
    wide{j,2} = prior;
    wide{j,3+nq} = local_row_status(computed,absentrow(j),rowok,fitted,rreasons,cells, ...
        statuswords,nq,override);
    wide{j,4+nq} = local_round(kish);
    wide{j,5+nq} = local_round(wk);
end
data = data(1:iline,:);

%---- the screen copy: numbers rounded as the viewer's other tables do ------
screen = data;
for k = 1:numel(screen)
    x = screen{k};
    if isnumeric(x) && isscalar(x) && ~isinteger(x)
        screen{k} = round(x,4);
    end
end

%---- the MATLAB table -------------------------------------------------------
%PriorRow is numeric; every other column is a cell column, also when all of
%its entries happen to be numbers, so that the tables of several strata have
%the same column types and stack with vertcat (psyrat_report).
tbl = table();
for k = 1:numel(columns)
    if strcmp(columns{k},'PriorRow')
        tbl.(columns{k}) = reshape(cell2mat(data(:,k)),[],1);
    else
        tbl.(columns{k}) = reshape(data(:,k),[],1);
    end
end

%---- the header lines -------------------------------------------------------
[common,stratum] = local_head(T,REL,s,sel,P,status,treasons,nr,nq,slabel,codes, ...
    check,nmissing,qual);
if any(marked)
    %(finding 9) one line names the marked cells and the variance-table rows
    %whose posterior means they show, followed by that table's own line
    stratum{end+1,1} = sprintf(['Stratum %s. Fitted-prior cells %s show the posterior ' ...
        'means of the variance components %s. %s'],slabel,strjoin(qnames(marked),', '), ...
        strjoin(msym(marked),', '),mline);
end

D = struct('status',status,'columns',{columns},'headers',{headers}, ...
    'data',{data},'screen',{screen},'table',tbl, ...
    'head_common',{common},'head_stratum',{stratum},'head',{[common; stratum]}, ...
    'wide',{wide},'wide_headers',{[{'Row','Prior'} qnames {'Row status','Kish fraction', ...
    'Weight k'}]},'nmissing',nmissing);
end

function txt = local_row_status(computed,absentrow,rowok,fitted,rreasons,cells,statuswords,nq,override)
%The row status of the by-prior layout.
if ~computed
    txt = ['not shown: ' statuswords];
elseif absentrow
    txt = 'row missing from the table';
elseif ~rowok
    if fitted
        txt = ['row not available (' strjoin(rreasons,'; ') ')'];
    else
        txt = ['row not estimable by reweighting (' strjoin(rreasons,'; ') ')'];
    end
else
    nbad = 0;
    for c = 1:min(nq,numel(cells))
        printed = local_get(cells(c),'printed',[NaN NaN NaN]);
        if ~(isequal(local_get(cells(c),'available',false),true) && isnumeric(printed) && ...
                numel(printed) == 3 && all(isfinite(printed(:))))
            nbad = nbad + 1;
        end
    end
    if fitted
        txt = 'shown (fitted prior)';
    else
        txt = 'shown';
    end
    if nbad > 0
        txt = sprintf('%s; %d of %d cells not shown',txt,nbad,nq);
    end
end
if override
    txt = ['TEST OVERRIDE: ' txt];
end
end

function x = local_round(x)
%A number at the screen's four decimals; words as they are.
if isnumeric(x) && isscalar(x)
    x = round(x,4);
end
end

% =========================================================================
function [common,stratum] = local_head(T,REL,s,sel,P,status,treasons,nr,nq,slabel,codes, ...
    check,nmissing,qual)
%The header lines (see the file header, OUTPUT). The numbers in the
%threshold line are read from the policy, never typed here.
common = cell(0,1);
common{end+1,1} = sprintf(['Prior sensitivity (Gamma analyses 15/16), occasion-SD prior: row 1 ' ...
    'is the fitted prior (the main table''s numbers); rows 2 to %d are alternative ' ...
    'occasion-SD priors, computed by importance reweighting of the stored draws, with no ' ...
    'refit. Each row has %d cells: posterior means with the two endpoints of the ' ...
    'equal-tailed credible interval, at the reference profile (every moderator at zero).'], ...
    max(nr,1),nq);
common{end+1,1} = ['A cell of an alternative row is shown only when its row passed the ' ...
    'reweighting checks (quadrature, Kish fraction, weight k) and the cell passed its own ' ...
    '(MCSE of the weighted mean, ESS at each endpoint, influence k). Otherwise its value ' ...
    'columns read: not estimable by reweighting; the Reason column gives the codes. A shown cell is ' ...
    'precise enough to print as a reweighted estimate; that is not a qualification of the ' ...
    'fit (see the fit qualification line).'];
try
    common{end+1,1} = sprintf(['Thresholds (psyrat_gamma_difftrt_policy): Kish fraction at ' ...
        'least %g; weight k below %g; ESS at each endpoint at least %g; influence k below ' ...
        '%g; MCSE within the precision-gate tolerance of the cell''s class.'], ...
        P.sensitivity.kish_fraction_min,P.sensitivity.weight_khat_max, ...
        P.sensitivity.ess_endpoint_min,P.sensitivity.influence_khat_max);
catch
    common{end+1,1} = 'Thresholds: the policy could not be read.';
end

stratum = cell(0,1);
stratum{end+1,1} = sprintf('Stratum %s. %s',slabel,local_status_sentence(status,treasons));
if nmissing > 0
    %m4: the table is malformed; its missing rows are listed and say so
    stratum{end} = sprintf(['%s The table is malformed: it holds %d of the %d prior rows ' ...
        'the policy lists; each missing row is listed, and its cells read: not shown (row ' ...
        'missing from the table).'],stratum{end},nr - nmissing,nr);
end
selection = local_get(T,'selection',[]);
if any(strcmp(status,{'completed','test_override'})) && isstruct(selection) && isscalar(selection)
    stratum{end+1,1} = sprintf('Stratum %s. %s',slabel,local_selection_sentence(selection));
else
    stratum{end+1,1} = sprintf(['Stratum %s. Selection: not resolved, because no rows were ' ...
        'computed.'],slabel);
end
stratum{end+1,1} = sprintf('Stratum %s. %s',slabel,local_fitted_count_sentence(REL,s));
if any(strcmp(status,{'completed','test_override'}))
    if isequal(local_get(T,'closure_hash_verified',false),true)
        stratum{end+1,1} = sprintf(['Stratum %s. Record provenance: the summary-code digest ' ...
            'stored with the record equals the installed one.'],slabel);
    else
        stratum{end+1,1} = sprintf(['Stratum %s. Record provenance: the record carries no ' ...
            'summary-code digest (not certified; not verified).'],slabel);
    end
end
%the fit qualification of this stratum: the stored records, or QUAL
try
    %(second review of 0ca2128, finding 4) the caller's evaluated verdict
    %for this selection when it holds one, else the stored records
    if isstruct(qual) && isscalar(qual) && isfield(qual,'run_line') && ...
            isfield(qual,'strata') && isfield(qual,'selection_line')
        G = qual;
    else
        G = psyrat_gamma_difftrt_gate_lines(REL,sel,check);
    end
    %M1: the verdict of the RUN first, then this stratum's own line
    if ~isempty(G.run_line)
        stratum{end+1,1} = G.run_line;
    end
    if numel(G.strata) >= s && ~isempty(G.strata(s).line)
        stratum{end+1,1} = G.strata(s).line;
    end
    %whether that stored verdict belongs to the selection of these rows
    if ~isempty(G.selection_line)
        stratum{end+1,1} = sprintf('Stratum %s. %s',slabel,G.selection_line);
    end
catch
    stratum{end+1,1} = 'Fit qualification: assessment unavailable.';
end
%the meaning of every reason code used in this stratum's lines
legend = local_legend(codes,P);
for k = 1:numel(legend)
    stratum{end+1,1} = sprintf('Stratum %s. Reason %s',slabel,legend{k}); %#ok<AGROW>
end
end

% =========================================================================
function txt = local_status_sentence(status,reasons)
why = strjoin(reasons,'; ');
switch status
    case 'completed'
        txt = 'Status: completed.';
    case 'test_override'
        txt = ['Status: TEST OVERRIDE (a test seam was used); these rows are not a ' ...
            'production sensitivity analysis.'];
    case 'record_missing'
        txt = ['Status: record missing. This result holds no prior-sensitivity record ' ...
            'for this stratum (a result saved before the record existed, or one whose ' ...
            'record could not be made). No reweighted number is shown, and none is ' ...
            'computed when the table is displayed or exported.'];
    case 'record_stale'
        %the sentence follows the reason (local_stale_words); a reason the
        %table does not know gets the general sentence
        txt = sprintf('Status: record stale (%s). %s None of its numbers is shown.', ...
            why,local_stale_sentence(reasons));
    case 'not_applicable'
        txt = sprintf(['Status: not applicable (%s). The sensitivity rows exist only for a ' ...
            'stratum with two fitted occasion levels of a Gamma analysis 15/16 result.'],why);
    case 'bad_selection'
        txt = sprintf('Status: not computed for this selection (%s).',why);
    case 'unavailable'
        txt = sprintf('Status: unavailable (%s). No row could be computed.',why);
    otherwise
        txt = sprintf('Status: %s (%s).',status,why);
end
end

function txt = local_stale_sentence(reasons)
%What a stale record means, one sentence per distinct reason the table gave
%(psyrat_gamma_difftrt_sensitivity_table, local_stale and the schema checks),
%in order; the general sentence for a reason not in the list. A record is
%made only at fit time: the table function never makes one, so no sentence
%says that reopening the result rebuilds it.
map = local_stale_words();
parts = {};
general = false;
for k = 1:numel(reasons)
    r = reasons{k};
    hit = 0;
    for m = 1:size(map,1)
        if strncmp(r,map{m,1},numel(map{m,1}))
            hit = m;
            break
        end
    end
    if hit == 0
        general = true;
    elseif ~any(strcmp(parts,map{hit,2}))
        parts{end+1} = map{hit,2}; %#ok<AGROW>
    end
end
if general || isempty(parts)
    parts{end+1} = ['The stored record does not belong to this result as it is now (other ' ...
        'draws, another prior, another seed, another policy version or other settings).'];
end
txt = strjoin(parts,' ');
end

function map = local_stale_words()
%Reason prefix -> sentence. ONE LINE PER REASON: a new stale reason of the
%table function is covered by adding one line here.
map = { ...
    'record_stale:content', ['The sensitivity record no longer matches the content check ' ...
        'stored when it was made (it was made before that check existed, or it has changed ' ...
        'since); fitting the result again with the current version makes a new record.']; ...
    'record_stale:summary_closure', ['The record was made under other summary code than ' ...
        'the code installed now. For the sensitivity estimates reported at the time, ' ...
        'consult the original export if one was saved.']; ...
    'record_stale:stored_', ['The draws stored with the result are not the draws the record ' ...
        'was made from.']; ...
    'record_stale:binding_unavailable', ['The draws the record was made from cannot be ' ...
        'compared with the draws stored now.']; ...
    'record_stale:priors', ['The fitted occasion-SD prior or the list of alternative ' ...
        'priors differs from the one the record was made with.']; ...
    'record_stale:seed', 'The record was made from another seed than the result holds.'; ...
    'record_stale:policy', ['The record was made under another version or other numbers ' ...
        'of the precision policy.']; ...
    'record_stale:engine_options', ['The record was made with other settings of the ' ...
        'occasion-prior engine.']; ...
    'record_stale:shape', 'The record''s arrays do not have the shape this result requires.'; ...
    'record_stale:not a sensitivity record', 'The stored record is not a sensitivity record of this schema.'; ...
    'record_stale:schema, stratum or analysis', ['The stored record is of another schema, ' ...
        'stratum or analysis.']};
end

function w = local_status_words(status)
%The short words that replace the numbers of a table that was not computed.
switch status
    case 'record_missing',  w = 'record missing';
    case 'record_stale',    w = 'record stale';
    case 'not_applicable',  w = 'not applicable';
    case 'bad_selection',   w = 'selection not usable';
    case 'unavailable',     w = 'unavailable';
    otherwise,              w = strrep(status,'_',' ');
end
end

function txt = local_selection_sentence(sel)
%The selection the table function resolved (T.selection): interval width,
%the D-study projection (trials per event and occasions) and the surface
%target. The occasion count here is the PROJECTION, which the next line keeps
%apart from the fitted count.
ci = local_get(sel,'CI',NaN);
obs = local_get(sel,'obs_ev',[]);
if isnumeric(obs) && numel(obs) == 2
    trials = sprintf('n'' (trials) event 1 = %g, event 2 = %g',obs(1),obs(2));
elseif isnumeric(obs) && isscalar(obs)
    trials = sprintf('n'' (trials) = %g',obs);
else
    trials = 'n'' (trials) not recorded';
end
nocc = local_get(sel,'nocc',[]);
if isnumeric(nocc) && isscalar(nocc)
    occ = sprintf('n'' (occasions) = %g',nocc);
else
    occ = 'n'' (occasions) not recorded';
end
target = local_text(local_get(sel,'surface_target',''));
if isempty(target)
    target = 'not recorded';
end
txt = sprintf(['Selection: %g%% equal-tailed intervals; D-study projection %s, %s; ' ...
    'surface target %s.'],100*ci,trials,occ,target);
end

function txt = local_fitted_count_sentence(REL,s)
%The FITTED occasion count of the stratum (REL.out.nocc, written at fit
%time), told apart from the D-study projection.
txt = 'Fitted occasion levels: not recorded.';
try
    n = REL.out.nocc;
    if isnumeric(n) && isreal(n) && numel(n) >= s && isfinite(n(s)) && n(s) == round(n(s))
        txt = sprintf(['Fitted occasion levels: %d (the count the model was fitted with, ' ...
            'not the D-study projection of the selection).'],n(s));
    end
catch
    %not recorded
end
end

% =========================================================================
function L = local_legend(codes,P)
%One sentence per distinct reason code (the text before the first colon),
%in order of first use. Unknown codes are listed as they are.
L = {};
if isempty(codes)
    return
end
base = cellfun(@(c) strtok(c,':'),codes,'UniformOutput',false);
base = unique(base,'stable');
num = @(f) local_policy_number(P,f);
for k = 1:numel(base)
    switch base{k}
        case 'kish_low'
            w = sprintf(['the Kish effective sample size of the importance weights is below ' ...
                '%s of the draws.'],num('kish_fraction_min'));
        case 'kish_unavailable'
            w = 'the Kish effective sample size could not be computed.';
        case 'weight_khat_high'
            w = sprintf('the estimated Pareto k of the importance weights is %s or more.', ...
                num('weight_khat_max'));
        case 'weight_khat_unavailable'
            w = 'the Pareto k of the importance weights could not be estimated.';
        case {'quadrature_failed','quadrature_unusable_draws'}
            w = 'the quadrature check of the occasion-prior weights failed for some draws.';
        case 'weights_constant_not_identical'
            w = 'the weights are constant although the prior differs from the fitted one.';
        case 'identical_prior_engine_mismatch'
            w = 'the engine''s weights for a prior equal to the fitted one were not constant.';
        case 'mcse_abs_high'
            w = 'the MCSE of the weighted mean exceeds the absolute tolerance of a bounded quantity.';
        case 'mcse_rel_mean_high'
            w = 'the MCSE of the weighted mean exceeds the tolerance times the absolute mean.';
        case 'mcse_rel_sd_high'
            w = 'the MCSE of the weighted mean exceeds the tolerance times the posterior SD.';
        case 'mcse_unavailable'
            w = 'the MCSE of the weighted mean could not be computed.';
        case 'ess_endpoint_low'
            w = sprintf('the effective sample size at an interval endpoint is below %s.', ...
                num('ess_endpoint_min'));
        case 'ess_endpoint_unavailable'
            w = 'the effective sample size at an interval endpoint could not be computed.';
        case 'influence_khat_high'
            w = sprintf('the k of the influence values of the mean is %s or more.', ...
                num('influence_khat_max'));
        case 'influence_khat_unavailable'
            w = 'the k of the influence values of the mean could not be estimated.';
        case 'sem_seam_mismatch'
            w = 'the SEM could not be tied to the production surface calculator.';
        case 'quantity_unavailable'
            w = 'the quantity was not returned for this result.';
        case 'chain_order_unavailable'
            w = 'chain order is unavailable, so no standard error can be formed.';
        case 'seam_not_ok'
            w = 'the per-draw seam did not reproduce the stored numbers.';
        case 'record_missing'
            w = 'no sensitivity record is stored for this stratum.';
        case 'record_stale'
            w = 'the stored record does not belong to this result as it is now.';
        case 'not_gamma_difftrt'
            w = 'the result is not a Gamma analysis 15/16 result.';
        case 'fitted_occasion_levels'
            w = 'the stratum does not have two fitted occasion levels.';
        case 'cells_missing'
            w = 'the row holds no cells.';
        case 'printed_nonfinite'
            w = 'the cell''s numbers are not finite.';
        case 'row_missing_from_table'
            w = 'the computed table does not hold this prior row (a malformed table).';
        case 'test_override'
            w = 'a test seam was used.';
        otherwise
            w = 'see the reason codes of psyrat_gamma_difftrt_sensitivity_table.';
    end
    L{end+1,1} = sprintf('%s: %s',base{k},w); %#ok<AGROW>
end
end

function t = local_policy_number(P,field)
t = 'the policy''s value';
try
    t = sprintf('%g',P.sensitivity.(field));
catch
    %left as words
end
end

% =========================================================================
function [names,text] = local_quantities(T,P)
%The quantity names, from T, else from the policy; and their descriptions.
names = {};
Qs = local_get(T,'quantities',[]);
if isstruct(Qs) && ~isempty(Qs) && isfield(Qs,'name')
    names = cellfun(@local_text,{Qs.name},'UniformOutput',false);
else
    rows = local_get(T,'rows',[]);
    if isstruct(rows) && ~isempty(rows) && isfield(rows,'cells') && isstruct(rows(1).cells) && ...
            ~isempty(rows(1).cells) && isfield(rows(1).cells,'name')
        names = cellfun(@local_text,{rows(1).cells.name},'UniformOutput',false);
    elseif isstruct(P) && isfield(P,'sensitivity') && isfield(P.sensitivity,'quantities')
        names = cellfun(@local_text,{P.sensitivity.quantities.name},'UniformOutput',false);
    end
end
text = cellfun(@local_describe,names,'UniformOutput',false);
end

function txt = local_describe(name)
%A quantity name of the policy in words. The universes follow the viewer's
%Reliability coefficient selector: CE equivalence (occasion fixed), CS
%stability (trial fixed), CES both random.
universes = struct('CE','equivalence (occasion fixed)','CS','stability (trial fixed)', ...
    'CES','equivalence and stability (both random)');
txt = name;
[head,tail] = strtok(name,'.');
tail = strrep(tail,'.','');
if isfield(universes,tail)
    u = universes.(tail);
    switch head
        case 'G',    txt = ['generalizability coefficient (relative error), ' u];
        case 'D',    txt = ['dependability coefficient (absolute error), ' u];
        case 'SEMg', txt = ['relative-error SEM (paired with G), ' u];
        case 'SEMd', txt = ['absolute-error SEM (paired with D), ' u];
    end
elseif strcmp(head,'occasion')
    switch tail
        case 'event1',     txt = 'occasion variance component, event 1';
        case 'event2',     txt = 'occasion variance component, event 2';
        case 'difference', txt = 'occasion variance component of the difference';
    end
end
end

function labels = local_row_labels(rows,P)
%The label of every prior row, from T, else from the policy's alternatives
%(the table function lists them even when the stored prior cannot be read).
labels = {};
if isstruct(rows) && ~isempty(rows) && isfield(rows,'label')
    labels = cellfun(@(x) local_or(local_text(x),'(label not readable)'),{rows.label}, ...
        'UniformOutput',false);
elseif isstruct(P) && isfield(P,'sensitivity') && isfield(P.sensitivity,'alternative_priors')
    alt = P.sensitivity.alternative_priors;
    labels = cell(1,numel(alt) + 1);
    labels{1} = 'fitted prior (not readable)';
    for j = 1:numel(alt)
        labels{j+1} = sprintf('%s, scale %g',char(string(alt(j).family)),alt(j).scale);
    end
end
end

function label = local_stratum_label(REL,s)
label = sprintf('%d',s);
try
    v = REL.out.labels;
    if iscell(v) && numel(v) >= s
        label = char(string(v{s}));
    end
catch
    %the index stands in
end
end

function [mnote,mline,msym] = local_marks(M,slabel,qnames,P)
%Second review of 999267d, finding 9 (header, MARKS OF THE FITTED POSTERIOR
%MEANS). MNOTE{c} is the variance table's note of quantity c of this stratum
%('' when it is not marked), MLINE the line psyrat_gamma_difftrt_mark_table
%writes for those rows, MSYM{c} the variance-table symbol of quantity c (''
%when it has no gated variance twin). Never throws: anything unreadable marks
%nothing, as in the variance table.
mnote = repmat({''},1,numel(qnames));
mline = '';
msym = repmat({''},1,numel(qnames));
try
    if isempty(M) || ~(isstruct(P) && isfield(P,'sensitivity') && ...
            isfield(P.sensitivity,'quantities') && isfield(P.sensitivity.quantities,'gated_name'))
        return
    end
    pn = {P.sensitivity.quantities.name};
    gn = {P.sensitivity.quantities.gated_name};
    pre = 'varcomp.';
    for c = 1:numel(qnames)
        p = find(strcmp(pn,qnames{c}),1);
        if ~isempty(p) && strncmp(gn{p},pre,numel(pre))
            msym{c} = gn{p}(numel(pre) + 1:end);
        end
    end
    use = ~cellfun(@isempty,msym);
    if ~any(use)
        return
    end
    %the variance table's own marking, on a table of the twins' rows
    Tq = table(repmat({slabel},nnz(use),1),reshape(msym(use),[],1), ...
        'VariableNames',{'stratum','symbol'});
    [Tm,lines] = psyrat_gamma_difftrt_mark_table(Tq,M,'varcomp');
    %the COLUMN decides whether a row is marked (under earlier summary code
    %the table comes back unmarked with one note line; nothing is marked)
    if ismember('mean_note',Tm.Properties.VariableNames) && ~isempty(lines)
        mnote(use) = reshape(cellstr(Tm.mean_note),1,[]);
        mline = lines{1};
    end
catch
    mnote = repmat({''},1,numel(qnames));
    mline = '';
end
end

function D = local_minimal(id)
%Last resort when even the rebuild failed: one line that says so.
columns = {'Stratum','PriorRow','Prior','Quantity','Description','Mean','CILower', ...
    'CIUpper','Status','Reason','KishFraction','WeightK','MCSE','ESSLower', ...
    'ESSUpper','InfluenceK'};
data = {'',1,'all rows','','','not shown (unavailable)','not shown (unavailable)', ...
    'not shown (unavailable)','not shown: unavailable',id,'not computed','not computed', ...
    'not computed','not computed','not computed','not computed'};
tbl = cell2table(data,'VariableNames',columns);
D = struct('status','unavailable','columns',{columns},'headers',{columns}, ...
    'data',{data},'screen',{data},'table',tbl,'head_common',{{'Prior sensitivity: unavailable.'}}, ...
    'head_stratum',{{['Reason: ' id]}},'head',{{'Prior sensitivity: unavailable.'; ['Reason: ' id]}});
end

% =========================================================================
% Small helpers
% =========================================================================
function x = local_num_or(v,words)
%A finite real number as itself; anything else as WORDS (never NaN, never
%Inf: the XLSX writer would store NaN as a blank and refuses Inf).
if (isnumeric(v) || islogical(v)) && isscalar(v) && isreal(v) && isfinite(double(v))
    x = double(v);
else
    x = words;
end
end

function tf = local_finite(v)
tf = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v);
end

function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function c = local_cellstr(v)
c = {};
if ischar(v) && ~isempty(v)
    c = {v};
elseif isstring(v)
    c = cellstr(v(:)');
elseif iscell(v)
    keep = cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),v);
    c = reshape(cellfun(@char,v(keep),'UniformOutput',false),1,[]);
end
end

function txt = local_text(v)
if ischar(v)
    txt = v;
elseif isstring(v) && isscalar(v)
    txt = char(v);
else
    txt = '';
end
end

function s = local_or(s,default)
if isempty(s)
    s = default;
end
end

function id = local_id(err)
id = err.identifier;
if isempty(id)
    id = 'unidentified';
end
end
