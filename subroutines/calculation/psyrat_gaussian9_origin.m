function tf = psyrat_gaussian9_origin(rel)
%PSYRAT_GAUSSIAN9_ORIGIN Static Gaussian DoD and its virtual descendants.
tf = false;
if ~isfield(rel,'analysis')
    return
end
isDod = strcmpi(rel.analysis,'ic_dodiff');
isVirtual = any(strcmpi(rel.analysis,{'ic','ic_diff'})) && local_has_virtual_origin(rel);
if ~(isDod || isVirtual)
    return
end
%Explicit family evidence has precedence. A missing family is historical
%Gaussian unless the original extraction left a Gamma dispersion stamp.
%An unknown explicit family cannot authenticate a non-Gaussian result.
family = '';
if isfield(rel,'family') && ~isempty(rel.family)
    family = strtrim(char(string(rel.family)));
end
hasGammaStamp = isfield(rel,'out') && isfield(rel.out,'gamma_disp') && ~isempty(rel.out.gamma_disp);
tf = ~strcmpi(family,'gamma') && ~(isempty(family) && hasGammaStamp);
end

function tf = local_has_virtual_origin(rel)
%These fields are emitted by the virtual writer, not by the ordinary one-
% or two-event fit. Accept incomplete copies that retain only one marker.
tf = (isfield(rel,'dod_virtual_source') && any(strcmpi(rel.dod_virtual_source,'ic_dodiff'),'all')) || ...
    (isfield(rel,'dod_virtual_events') && ~isempty(rel.dod_virtual_events)) || ...
    (isfield(rel,'dod_virtual_group') && ~isempty(rel.dod_virtual_group));
if tf || ~isfield(rel,'dod_map') || numel(rel.dod_map) ~= 4 || ...
        ~(isstring(rel.dod_map) || iscellstr(rel.dod_map))
    return
end
%Ordinary fits initialize this field to an empty cell. A four-event map
%on a one- or two-event result is retained from its source fit.
labels = strtrim(string(rel.dod_map(:)));
tf = all(~ismissing(labels) & strlength(labels) > 0) && numel(unique(labels)) == 4;
end
