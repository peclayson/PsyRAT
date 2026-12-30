function draws = psyrat_gamma_trt_draws(pd,gloc,eloc,field)
%Read one Gamma 5 draw carrier and recover absent cached fields by fit label.
%A recorded empty or malformed raw value is reported as such by the caller.
rs = pd.relsummary;
if isfield(rs,'data') && isstruct(rs.data) && isfield(rs.data,'g') && ...
        numel(rs.data.g) >= gloc && isfield(rs.data.g,'e') && ...
        numel(rs.data.g(gloc).e) >= eloc
    event = rs.data.g(gloc).e(eloc);
    if isfield(event,field)
        carrier = event.(field);
        if ~isstruct(carrier) || ~isscalar(carrier)
            draws = NaN;
            return;
        elseif isfield(carrier,'raw')
            draws = carrier.raw;
            return;
        end
    end
end

draws = [];
rel = pd.rel;
if ~isfield(rel,'out') || ~isstruct(rel.out) || ~isfield(rel.out,field) || ...
        isempty(rel.out.(field))
    return;
end
block = rel.out.(field);
if ~isnumeric(block) && ~iscell(block)
    draws = NaN;
    return;
end
hasGroups = ~isequal(lower(string(rel.groups)),"none");
hasEvents = ~isequal(lower(string(rel.events)),"none");
if ~hasGroups && ~hasEvents
    % Singleton fit without needing a specific display label.
    if (iscell(block) && numel(block) ~= 1) || (~iscell(block) && size(block,2) ~= 1)
        return;
    end
    col = 1;
else
    if ~isfield(rel.out,'labels')
        return;
    end
    names = strings(0,1);
    if hasGroups
        groups = string(rel.groups);
        names(end+1) = groups(gloc);
    end
    if hasEvents
        events = string(rel.events);
        names(end+1) = events(eloc);
    end
    col = find(strcmp(string(rel.out.labels),strjoin(names,'_;_')));
    if ~isscalar(col) || col > numel(rel.out.labels) || ...
            (~iscell(block) && col > size(block,2)) || (iscell(block) && col > numel(block))
        return;
    end
end
if iscell(block) && isempty(block{col})
    return;
end
try
    draws = psyrat_draw_column(block,col);
catch err
    if strcmp(err.identifier,'PsyRAT:drawColumn')
        draws = NaN;
    else
        rethrow(err);
    end
end
end
