function status = psyrat_gaussian9_pair_status(pd,gloc,cutoff)
%PSYRAT_GAUSSIAN9_PAIR_STATUS Guard rendered Gaussian DoD pair summaries.
status = '';
if ~psyrat_gaussian9_origin(pd.rel) || ~strcmpi(pd.rel.analysis,'ic_diff')
    return
end
[metric,status] = psyrat_gaussian9_pair_label(pd);
if ~isempty(status)
    return
end
group = pd.relsummary.group(gloc);
score = group.diffscore;

fallback = isfield(score,'trlcutoff') && isstruct(score.trlcutoff) && ...
    isfield(score.trlcutoff,'ntrials') && isequal(score.trlcutoff.ntrials,-1);
if cutoff
    row = score.trlcutoff;
    status = local_check_metric(row,metric);
    if ~isempty(status)
        return
    end
    if ~isfield(row,'ntrials') || ~isnumeric(row.ntrials) || ...
            ~isscalar(row.ntrials) || ~isreal(row.ntrials) || ~isfinite(row.ntrials)
        status = 'Withheld (trial counts unavailable)';
        return
    end
    if row.ntrials > 0 && row.ntrials == fix(row.ntrials)
        %A found common cutoff has the same integer count for both events.
        if isfield(row,'effective_counts') && ...
                ~local_counts_match(row.effective_counts,[row.ntrials row.ntrials])
            status = 'Withheld (trial count mismatch)';
        end
        return
    elseif row.ntrials ~= -1
        status = 'Withheld (trial counts unavailable)';
        return
    end
end
%The main row and any unattained cutoff are aliases of one observed
%reference. Compare both records even when only the main row is rendered.
sources = {};
if isfield(score,'effective_counts')
    sources{end+1} = score.effective_counts;
end
if fallback && isfield(score.trlcutoff,'effective_counts')
    sources{end+1} = score.trlcutoff.effective_counts;
end
[observed,choices] = local_legacy_counts(group.event);
known = isfinite(observed);
if isempty(sources) && all(known)
    sources{1} = observed;
end

if any(~cellfun(@local_valid_counts,sources))
    status = 'Withheld (trial counts unavailable)';
    return
end
if ~isempty(sources)
    counts = sources{1}(:)';
    if any(~cellfun(@(n) local_counts_match(n,counts),sources)) || ...
            any(counts(known) ~= observed(known)) || ...
            ~any(all(~isfinite(choices) | choices == counts,2))
        status = 'Withheld (trial count mismatch)';
        return
    end
else
    %Partial alternatives can rule out a recorded count but do not establish
    %a missing count vector. Infer one only if every compatible whole
    %alternative is complete and identifies the same vector.
    observedChoices = choices(:,known);
    compatible = all(~isfinite(observedChoices) | observedChoices == observed(known),2);
    if ~any(compatible)
        status = 'Withheld (trial count mismatch)';
        return
    end
    counts = unique(choices(compatible,:),'rows');
    if any(~isfinite(counts),'all')
        counts = zeros(0,2);
    end
end

if strcmp(metric,'Generalizability')
    return
end
if isempty(counts) || size(counts,1) ~= 1
    status = 'Withheld (trial counts unavailable)';
elseif ~psyrat_gaussian9_equal_counts(counts)
    status = 'Withheld (unequal trials)';
end
end

function status = local_check_metric(row,metric)
status = '';
if ~isfield(row,'est_type')
    return
end
type = row.est_type;
if ~((ischar(type) && isrow(type)) || (isstring(type) && isscalar(type) && ~ismissing(type))) || ...
        ~any(strcmpi(strtrim(type),{'dep','dependability','gen','generalizability'}))
    status = 'Withheld (coefficient unavailable)';
elseif ~any(strcmpi(strtrim(type),{metric,metric(1:3)}))
    status = 'Withheld (coefficient mismatch)';
end
end

function [observed,choices] = local_legacy_counts(events)
observed = [NaN NaN];
choices = NaN(2,2);
if numel(events) ~= 2
    return
end
for k = 1:2
    if isfield(events(k),'dep')
        observed(k) = local_read_count(events(k).dep,'meas');
    end
end
if ~isfield(events,'trlinfo')
    return
end
%Keep each surviving position in each original selection rule. A missing
%field relaxes only its own position and cannot erase evidence on a sibling.
for k = 1:2
    choices(:,k) = [local_read_count(events(k).trlinfo,'mean'); ...
        local_read_count(events(k).trlinfo,'med')];
end
end

function n = local_read_count(container,field)
n = NaN;
if isstruct(container) && isscalar(container) && isfield(container,field)
    candidate = container.(field);
    if isnumeric(candidate) && isscalar(candidate) && isreal(candidate) && ...
            isfinite(candidate) && candidate > 0
        n = double(candidate);
    end
end
end

function tf = local_valid_counts(counts)
tf = isnumeric(counts) && isreal(counts) && numel(counts) == 2 && ...
    all(isfinite(counts)) && all(counts > 0);
end

function tf = local_counts_match(a,b)
tf = local_valid_counts(a) && local_valid_counts(b) && all(a(:) == b(:));
end
