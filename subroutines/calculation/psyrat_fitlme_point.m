function point = psyrat_fitlme_point(rel,index)
% Original REML component estimates for a versioned, fitted G/D summary.
% Saved runs without a coefficient-point policy retain their historical mean.
point = [];
if ~isfield(rel,'engine') || ~strcmpi(rel.engine,'fitlme') || ...
        ~isfield(rel,'engine_meta') || ~isfield(rel.engine_meta,'coefficient_point_estimator')
    return
end
mode = rel.engine_meta.coefficient_point_estimator;
if strcmp(mode,'bootstrap_mean')
    return
end
if ~strcmp(mode,'original_reml')
    error('PsyRAT:coefficientPointPolicy','Unknown fitlme coefficient point policy.');
end
fits = rel.engine_meta.fits;
labels = cellstr(rel.out.labels);
if numel(fits) ~= numel(labels) || ~strcmp(fits(index).label,labels{index})
    error('PsyRAT:coefficientPointFit','Missing original REML fit for the requested stratum.');
end
% A result can be saved although an original fit failed the validity check: the
% user declined the rerun, and the viewer names the fit. That stratum keeps the
% mean of its bootstrap refits, and the exports say so. The refits are simulated
% from the failed estimates, so this mean does not repair the fit.
if ~fits(index).original.valid
    return
end
if isempty(fits(index).point)
    error('PsyRAT:coefficientPointFit','Missing original REML estimates for the requested stratum.');
end
point = fits(index).point;
end
