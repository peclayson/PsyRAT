classdef PsyRATGammaQuarticPriorReference
    % Independent prior reference for new Gamma dynamic two-facet models.
    % Density proportional to half-t_3(s; a)*exp(-(s/c)^4), s >= 0.
    % c and a are fixed positive scales. No production model/helper is used.
    methods (Static)
        function value = logKernel(s,a,c)
            localScales(a,c);
            value = log(4/(pi*sqrt(3)*a))-2*log1p(s.^2/(3*a^2))-(s/c).^4;
            value(s<0) = -Inf;
        end

        function value = normalization(a,c)
            localScales(a,c);
            value = integral(@(s) exp(PsyRATGammaQuarticPriorReference.logKernel(s,a,c)), ...
                0,Inf,'RelTol',1e-11,'AbsTol',1e-12);
        end

        function value = expSquareMoment(a,c,q)
            % E[exp(q*S^2)]; integrate the combined log exponent to avoid
            % multiplying an overflowing exp(q*s^2) by an underflowing tail.
            localScales(a,c);
            if ~isscalar(q) || ~isfinite(q) || q<0
                error('quarticReference:moment','Moment exponent must be finite and nonnegative.');
            end
            numerator = integral(@(s) exp( ...
                PsyRATGammaQuarticPriorReference.logKernel(s,a,c)+q*s.^2), ...
                0,Inf,'RelTol',1e-10,'AbsTol',1e-12);
            value = numerator/PsyRATGammaQuarticPriorReference.normalization(a,c);
            if ~isfinite(value)
                error('quarticReference:numericalRange', ...
                    'The finite moment exceeds this numerical integration regime.');
            end
        end

        function [draws,info] = sample(n,a,c,seed)
            % Exact rejection: independent Student t_3 proposal from its normal
            % /chi-square construction, folded positive; accept exp(-(s/c)^4).
            % No normalization constant, inverse CDF, Statistics Toolbox or
            % production prior sampler is needed.
            localScales(a,c);
            if ~isscalar(n) || ~isfinite(n) || n<1 || n~=round(n)
                error('quarticReference:count','Draw count must be a positive integer.');
            end
            if nargin >= 4
                previous = rng;
                cleanup = onCleanup(@() rng(previous)); %#ok<NASGU>
                rng(seed,'twister');
            end
            draws = zeros(n,1); retained=0; proposed=0; accepted=0;
            while retained<n
                batch = min(100000,max(1024,ceil(1.3*(n-retained))));
                z = randn(batch,1);
                chi = sum(randn(batch,3).^2,2);
                candidate = abs(a*z./sqrt(chi/3));
                keep = log(rand(batch,1)) < -(candidate/c).^4;
                values = candidate(keep);
                take = min(numel(values),n-retained);
                draws(retained+(1:take)) = values(1:take);
                retained = retained+take;
                proposed = proposed+batch; accepted = accepted+numel(values);
            end
            info = struct('proposed',proposed,'accepted',accepted, ...
                'acceptance',accepted/proposed,'core_scale',a,'tail_scale',c);
        end
    end
end

function localScales(a,c)
if ~isnumeric(a) || ~isreal(a) || ~isscalar(a) || ~isfinite(a) || a<=0 || ...
        ~isnumeric(c) || ~isreal(c) || ~isscalar(c) || ~isfinite(c) || c<=0
    error('quarticReference:scale','Core and tail scales must be finite positive scalars.');
end
end
