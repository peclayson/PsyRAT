function [trial_divisor,occasion_divisor] = psyrat_difftrt_covcount(obs,nocc,rule)
%Covariance divisors for two-event trial x occasion average scores.
%harmonic preserves the established coefficient convention. nested_shared_trials
%uses the exact overlap of ordinal trial sets 1:n1 and 1:n2, with the same
%occasion set in both events. It is used only by new gamma analyses 15/16.
%For noninteger effective/median counts, this is an algebraic interpolation;
%literal nested ordinal sets require integer counts.
if strcmp(rule,'harmonic')
    trial_divisor = psyrat_harmmean(obs);
    occasion_divisor = psyrat_harmmean(nocc);
elseif strcmp(rule,'nested_shared_trials')
    obs = local_paircount(obs,'obs');
    nocc = local_paircount(nocc,'nocc');
    if nocc(1) ~= nocc(2)
        error('varargin:nocc','Exact shared-trial projection requires equal shared occasion counts.');
    end
    trial_divisor = max(obs);
    occasion_divisor = nocc(1);
else
    error('varargin:countrule','Unknown difference-score covariance count rule.');
end
end

function x = local_paircount(x,name)
if ~isnumeric(x) || ~isreal(x) || ~isvector(x) || ...
        ~any(numel(x) == [1 2]) || any(~isfinite(x)) || any(x < 1)
    error(['varargin:' name],'%s must be a finite positive scalar or event pair.',name);
end
x = x(:)';
if isscalar(x); x = [x x]; end
end
