function text = psyrat_d_summary_notice(psyrat_data, coefficientField, reltype)
%PSYRAT_D_SUMMARY_NOTICE Caution for the D coefficients an output uses.
% Supply a summary field name, field names for a mixed output, or the
% numeric coefficient selection already resolved by the caller.
text = '';
if ~isfield(psyrat_data,'rel') || ~isfield(psyrat_data,'relsummary')
    return
end
summary = psyrat_data.relsummary;
if nargin < 3
    if ~isfield(summary,'reltype')
        return
    end
    reltype = summary.reltype;
end
if isnumeric(coefficientField)
    isD = isequal(coefficientField,1);
else
    if ischar(coefficientField) || isstring(coefficientField)
        coefficientField = cellstr(coefficientField);
    end
    isD = any(cellfun(@(name) localAbsolute(summary,name), coefficientField));
end
if isD
    text = psyrat_d_occasion_notice(psyrat_data.rel,reltype);
end
end

function isD = localAbsolute(summary,field)
if isfield(summary,field) && ~isempty(summary.(field))
    isD = isequal(summary.(field),1);
    return
end
name = [field '_name'];
isD = ~isfield(summary,name) || ~strcmpi(summary.(name),'gen');
end
