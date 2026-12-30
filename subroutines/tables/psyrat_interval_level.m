function out = psyrat_interval_level(rel,level,as_percent)
% Render the recorded level at the precision needed to replay method selection.
label = psyrat_interval_label(rel);
if as_percent
    if strcmp(label,'Confidence interval')
        out = sprintf('%s: %s%% (level %s)', label, jsonencode(100*level), jsonencode(level));
    else
        out = sprintf('%s: %g%%',label,100*level);
    end
elseif strcmp(label,'Confidence interval')
    out = sprintf('%s: %s',label,jsonencode(level));
else
    out = sprintf('%s: %.3g',label,level);
end
end
