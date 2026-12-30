function text = psyrat_d_occasion_notice(rel,reltype,stratum)
% Notice beside Bayesian D when the fitted occasion variance has two levels.
% Gamma analyses 10 and 18: two, three or four levels. In simulated data with
% two to four occasions D across occasions was not recovered (manual, 15.4).
% reltype: 1 = CE, 2 = CS, 3 = CES, 'all' = a table with multiple types.
% Pass an optional one-based fitted stratum index for a single-stratum view.
% Counts describe the fit, independent of the projected number of occasions.
text = '';
if nargin < 2 || ~isstruct(rel) || ~isscalar(rel) || ~isfield(rel,'analysis')
    return
end
mixed = isequal(reltype,'all') || isequal(reltype,"all");
if ~mixed && ~(isequal(reltype,2) || isequal(reltype,3))
    return
end
% Legacy fits predate the engine field and were estimated by CmdStan. This
% is the same convention used in psyrat_provenance_lines for saved results.
if isfield(rel,'engine') && ~isempty(rel.engine) && ~any(strcmpi(rel.engine,{'cmdstan','hmc'}))
    return
end
% nocc is the distinct fitted count only for these two-facet dynamic arms.
stored = {'ic_dynrel_trt','ic_dynrel_sserrvar_trt','ic_diff_dynrel_trt', ...
    'ic_diff_dynrel_sserrvar_trt','ic_diff_dynrel_trt_rescor', ...
    'ic_diff_dynrel_sserrvar_trt_rescor','ic_diff_dynrel_sserrvar_trt_rho'};
fromRows = {'trt','trt_sserrvar','trt_diff','trt_splits','ic_dodiff_dynrel_sserrvar_trt'};
if ~(ischar(rel.analysis) || (isstring(rel.analysis) && isscalar(rel.analysis))) || ...
        ~any(strcmp(rel.analysis,[stored fromRows]))
    return
end
out = struct();
if isfield(rel,'out') && isstruct(rel.out) && isscalar(rel.out)
    out = rel.out;
end
labels = strings(0,1);
if isfield(out,'labels') && ~isempty(out.labels)
    labels = localLabels(out.labels);
elseif isfield(out,'glabels') && ~isempty(out.glabels)
    labels = localLabels(out.glabels);
end
if isempty(labels)
    labels = string(missing);
end
n = numel(labels);
counts = nan(n,1);
if any(strcmp(rel.analysis,stored))
    if isfield(out,'nocc') && isnumeric(out.nocc) && isreal(out.nocc) && ...
            isvector(out.nocc) && numel(out.nocc)==n
        values = out.nocc(:);
        valid = isfinite(values) & values>=1 & values==fix(values);
        counts(valid) = values(valid);
    end
elseif isfield(rel,'data') && istable(rel.data) && ...
        ismember('time',rel.data.Properties.VariableNames)
    % Case 29's out.nocc contains per-person medians for the four contrast
    % cells; case 24 uses the fitted occasion union for its random effect.
    for k = 1:numel(labels)
        counts(k) = localRowCount(rel,labels(k),n==1);
    end
end
indices = 1:n;
if nargin >= 3 && ~isempty(stratum)
    if ~isnumeric(stratum) || ~isscalar(stratum) || ~ismember(stratum,indices)
        return
    end
    indices = stratum;
end
most = 2; limit = 'only two';
if any(strcmp(rel.analysis,{'trt_diff','ic_diff_dynrel_trt_rescor'})) && ...
        isfield(rel,'family') && strcmpi(strtrim(char(string(rel.family))),'gamma')
    most = 4; limit = 'fewer than five';
end
words = {'two','three','four'};
found = '';     % one sentence per count, each with its strata
for k = 2:most
    at = indices(counts(indices)==k);
    if ~isempty(at)
        found = [found sprintf('Only %s occasions were fitted%s. ',words{k-1},localWhere(at,labels))]; %#ok<AGROW>
    end
end
unknown = indices(isnan(counts(indices)));
if isempty(found) && isempty(unknown)
    return
end
if mixed
    target = 'D for stability (CS) and for equivalence and stability (CES)';
else
    target = 'D';
end
if ~isempty(found)
    text = [found sprintf(['%s can be sensitive to the prior for between-occasion variance. ' ...
        'Report the interval and check plausible priors where possible.'], target)];
end
if ~isempty(unknown)
    condition = sprintf(['The fitted occasion count is unavailable%s. With %s fitted ' ...
        'occasions, %s can be sensitive to the prior for between-occasion variance.'], ...
        localWhere(unknown,labels), limit, target);
    text = strtrim([text ' ' condition]);
end
end

function labels = localLabels(value)
if ischar(value) || isstring(value) || iscellstr(value)
    labels = string(value);
    labels = labels(:);
elseif iscell(value)
    % Some saved results wrap each individual stratum name in another cell.
    labels = repmat(string(missing),numel(value),1);
    for k=1:numel(value)
        name = value{k};
        if iscell(name) && isscalar(name); name = name{1}; end
        if (ischar(name) && isrow(name)) || (isstring(name) && isscalar(name))
            labels(k) = string(name);
        end
    end
else
    labels = strings(0,1);
end
end

function count = localRowCount(rel,label,singleStratum)
count = NaN;
data = rel.data;
vars = data.Properties.VariableNames;
% If legacy metadata is missing, a facet column cannot be assigned safely.
% When the column is absent the fit cannot be divided on that facet.
if ~isfield(rel,'groups') && ismember('group',vars); return; end
grouped = isfield(rel,'groups') && ~localAbsent(rel.groups);
% Group/event chunks only in simple-score and nonparallel splits designs.
% Each difference fit instead uses every contrast event within its group.
eventChunks = any(strcmp(rel.analysis,{'trt','trt_sserrvar','trt_splits'}));
if eventChunks && ~isfield(rel,'events') && ismember('event',vars); return; end
byEvent = eventChunks && isfield(rel,'events') && ~localAbsent(rel.events);
if (grouped || byEvent) && (ismissing(label) || label==""); return; end
if ~grouped && ~byEvent && ~singleStratum; return; end
if (grouped && ~ismember('group',vars)) || (byEvent && ~ismember('event',vars))
    return
end
rows = true(height(data),1);
if grouped && byEvent
    tuple = [string(data.group),string(data.event)];
    rows = tuple(:,1) + "_;_" + tuple(:,2) == label;
    if size(unique(tuple(rows,:),'rows'),1)~=1; return; end
elseif grouped
    rows = string(data.group)==label;
elseif byEvent
    rows = string(data.event)==label;
end
if ~any(rows) || any(ismissing(data.time(rows)))
    return
end
if strcmp(rel.analysis,'trt_diff')
    % In concurrent fits only person/occasion keys shared by both events
    % have any paired observations. The union of the input rows can overcount.
    if ~isfield(rel,'diffrescor') || ~isscalar(rel.diffrescor) || ...
            ~ismember(rel.diffrescor,[1 2])
        return
    end
    if rel.diffrescor==2
        if ~all(ismember({'id','event'},vars)); return; end
        events = unique(string(data.event(rows)));
        if numel(events)~=2; return; end
        key = data(rows,{'id','time'});
        event = string(data.event(rows));
        key = intersect(key(event==events(1),:),key(event==events(2),:),'rows');
        if ~isempty(key); count = numel(unique(key.time)); end
        return
    end
end
count = numel(unique(data.time(rows)));
end

function yes = localAbsent(value)
% A cell containing the literal label 'none' is an actual facet level.
yes = (ischar(value) || (isstring(value) && isscalar(value))) && strcmpi(value,'none');
end

function location = localWhere(indices,labels)
location = '';
if numel(labels)<=1; return; end
names = labels(indices);
for i=1:numel(indices)
    if ismissing(names(i)) || strlength(strtrim(names(i)))==0
        names(i) = string(indices(i));
    end
end
if isscalar(names)
    location = [' in stratum ' char(names)];
else
    location = [' in strata ' char(strjoin(names,', '))];
end
end
