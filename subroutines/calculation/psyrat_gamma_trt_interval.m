function [stats, text] = psyrat_gamma_trt_interval(draws,ciedge)
%Report equal-tailed intervals without a point estimate for the SDs and SEMs of
%Gamma 5 and 10.
%Do not silently filter invalid draws or present an interval endpoint as a
%point estimate. Keep separate status fields for scripts and export text.

stats = struct('m',NaN,'ll',NaN,'ul',NaN, ...
    'point_status','withheld','interval_status','missing');
if isempty(draws)
    text = 'Withheld (CI unavailable)';
elseif ~isnumeric(draws) || ~isreal(draws) || ~isvector(draws) || ...
        any(~isfinite(draws) | draws < 0)
    stats.interval_status = 'invalid';
    text = 'Withheld (invalid draws)';
elseif isempty(ciedge)
    text = 'Withheld (CI width unavailable)';
elseif ~isfinite(ciedge) || ciedge < 0 || ciedge > .5
    stats.interval_status = 'invalid';
    text = 'Withheld (invalid CI width)';
elseif ciedge == 0
    % The sample maximum is not an upper endpoint of the posterior support.
    stats.interval_status = 'noninterior';
    text = 'Withheld (100% CI unavailable)';
else
    limits = quantile(draws,[ciedge,1-ciedge]);
    stats.ll = limits(1);
    stats.ul = limits(2);
    stats.interval_status = 'available';
    text = sprintf('Withheld CI [%0.2f %0.2f]',stats.ll,stats.ul);
end
end
