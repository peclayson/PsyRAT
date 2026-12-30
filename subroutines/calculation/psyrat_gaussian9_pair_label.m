function [label,problem,eventLabel,eventProblem] = psyrat_gaussian9_pair_label(pd)
%PSYRAT_GAUSSIAN9_PAIR_LABEL Reconcile the cached virtual pair's selectors.
label = '';
problem = '';
eventLabel = '';
eventProblem = '';
if ~isfield(pd,'rel') || ~psyrat_gaussian9_origin(pd.rel) || ...
        ~strcmpi(pd.rel.analysis,'ic_diff') || ~isfield(pd,'relsummary')
    return
end
summary = pd.relsummary;
events = [local_signal(summary,'gcoeff',true), local_signal(summary,'gcoeff_name',false)];
[eventLabel,eventProblem] = local_agree(events);
if isempty(eventLabel)
    eventLabel = 'Reliability';
end

%The virtual pair and its event rows share one selected coefficient. A cached
%score label alone cannot corroborate the choice that produced its numbers.
selected = [events, local_signal(summary,'diffgcoeff',true), ...
    local_signal(summary,'diffgcoeff_name',false)];
[label,problem] = local_agree(selected);
if ~isempty(problem)
    return
end
if ~isfield(summary,'group') || numel(summary.group) ~= 1 || ...
        ~isfield(summary.group,'diffscore') || ~isstruct(summary.group.diffscore) || ...
        ~isscalar(summary.group.diffscore)
    label = '';
    problem = 'Withheld (coefficient unavailable)';
    return
end
score = summary.group.diffscore;
type = local_signal(score,'est_type',false);
aliasType = 0;
if isfield(score,'trlcutoff') && isstruct(score.trlcutoff) && ...
        isscalar(score.trlcutoff) && isfield(score.trlcutoff,'ntrials') && ...
        isequal(score.trlcutoff.ntrials,-1)
    %An unattained cutoff copies the same evaluation, including its ICC.
    aliasType = local_signal(score.trlcutoff,'est_type',false);
end
[label,problem] = local_agree([selected,type,aliasType]);
end

function index = local_signal(source,field,numeric)
index = 0;
if ~isfield(source,field)
    return
end
value = source.(field);
index = NaN;
if numeric
    if isnumeric(value) && isscalar(value) && isreal(value) && ismember(value,[1 2])
        index = double(value);
    end
elseif (ischar(value) && isrow(value)) || (isstring(value) && isscalar(value) && ~ismissing(value))
    if any(strcmpi(strtrim(value),{'dep','dependability'}))
        index = 1;
    elseif any(strcmpi(strtrim(value),{'gen','generalizability'}))
        index = 2;
    end
end
end

function [label,problem] = local_agree(indices)
label = '';
problem = '';
indices = unique(indices(indices ~= 0));
if isempty(indices) || any(isnan(indices))
    problem = 'Withheld (coefficient unavailable)';
elseif numel(indices) ~= 1
    problem = 'Withheld (coefficient mismatch)';
else
    labels = {'Dependability','Generalizability'};
    label = labels{indices};
end
end
