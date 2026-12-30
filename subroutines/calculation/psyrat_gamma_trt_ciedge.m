function edge = psyrat_gamma_trt_ciedge(summary)
%Do not infer the credible width of a legacy summary from its numeric limits.
edge = [];
if isfield(summary,'ciperc') && ~isempty(summary.ciperc)
    width = summary.ciperc;
    if isnumeric(width) && isscalar(width) && isreal(width)
        edge = (1-width)/2;
    else
        edge = NaN;
    end
end
end
