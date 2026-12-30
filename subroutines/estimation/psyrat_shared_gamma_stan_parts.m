function [copula_fun,dim_data,dim_parameters,dim_priors,dim_predictor] = psyrat_shared_gamma_stan_parts(p,dynamic,tailStable)
% Paired Gamma likelihood and optional event-specific mean and log-shape slopes.
if nargin<3; tailStable=false; end
dim_data = {};
dim_parameters = {};
dim_priors = {};
dim_predictor = {};
cdf_lines = {'    real u1 = gamma_cdf(y1 | shape1, rate1);';
             '    real u2 = gamma_cdf(y2 | shape2, rate2);'};
if dynamic
    cdf_lines = {'    real u1 = gamma17_probability(shape1, rate1 * y1);';
                 '    real u2 = gamma17_probability(shape2, rate2 * y2);'};
    dim_data = {'int<lower=1> KDIM;'; 'vector[NOBS*KDIM] Xdim_vec;'};
    dim_parameters = {'matrix[KDIM,2] b_dim;'; 'matrix[KDIM,2] b_nu_dim;'};
    dim_priors = {sprintf('to_vector(b_dim) ~ normal(0,%g);',p.b); ...
        sprintf('to_vector(b_nu_dim) ~ normal(0,%g);',p.b_nu)};
    dim_predictor = {
        'for (k in 1:KDIM) {'
        '  vector[NOBS] x = segment(Xdim_vec,(k-1)*NOBS+1,NOBS);'
        '  mu1 += x*b_dim[k,1]; mu2 += x*b_dim[k,2];'
        '  nu1 += x*b_nu_dim[k,1]; nu2 += x*b_nu_dim[k,2];'
        '}'
        };
end
two_scores = {
    '    real z1;'
    '    real z2;'
    '    real one_minus_r2 = 1 - square(rho);'
    '    real log_c;'
    '    u1 = fmin(1 - 1e-10, fmax(1e-10, u1));'
    '    u2 = fmin(1 - 1e-10, fmax(1e-10, u2));'
    '    z1 = inv_Phi(u1);'
    '    z2 = inv_Phi(u2);'
    };
score_lines = [cdf_lines;two_scores];
if tailStable
    score_lines = {
        '    real z1 = gamma18_normal_score(shape1, rate1 * y1);'
        '    real z2 = gamma18_normal_score(shape2, rate2 * y2);'
        '    real one_minus_r2 = 1 - square(rho);'
        '    real log_c;'
        };
end
copula_fun = [{
    '  real biv_scaled_chisq_copula_log_density(real y1, real y2,'
    '    real mu1, real mu2, real nu1, real nu2, real rho) {'
    '    if (y1 <= 0 || y2 <= 0) {'
    '      return negative_infinity();'
    '    }'
    '    real shape1 = 0.5 * nu1;'
    '    real shape2 = 0.5 * nu2;'
    '    real rate1 = 0.5 * nu1 / mu1;'
    '    real rate2 = 0.5 * nu2 / mu2;'
    }; score_lines; {
    '    log_c = -0.5 * log(one_minus_r2)'
    '      - 0.5 * (square(rho) * (square(z1) + square(z2)) - 2 * rho * z1 * z2) / one_minus_r2;'
    '    return gamma_lpdf(y1 | shape1, rate1) + gamma_lpdf(y2 | shape2, rate2) + log_c;'
    '  }'
    }];
if dynamic
    % CmdStan 2.36's gamma_cdf shape derivative can disagree with the
    % derivative of its log density in the fitted range. Differentiate
    % the convergent lower series or upper continued fraction directly.
    % An integer shape can terminate the continued fraction in value while
    % its shape derivative still changes. Continue for at least 64 terms
    % near integers. Check both branches against values and derivatives.
    if tailStable
        head = {'  real gamma18_normal_score(real a, real x) {';
            '    real log_factor;';
            '    if (x == 0) return inv_Phi(1e-10);';
            '    if (is_inf(x)) return -inv_Phi(1e-10);'};
        % Work on the small tail all the way into the normal quantile. Forming
        % 1-Q before inv_Phi lost finite-difference precision on a two-visit pair.
        lower = {'        if (term <= 1e-14 * series) {';
            '          real log_p = log_factor - log(a) + log(series);';
            '          if (log_p <= -log(2.0)) return inv_Phi(fmax(1e-10, exp(log_p)));';
            '          return -inv_Phi(fmax(1e-10, -expm1(log_p)));';
            '        }'};
        upper = '          return -inv_Phi(fmax(1e-10, exp(log_factor + log(fraction))));';
        failure = '    reject("Gamma 18 CDF did not converge at shape ", a, " and argument ", x);';
    else
        head = {'  real gamma17_probability(real a, real x) {';
            '    real log_factor;'; '    if (x == 0) return 0;'; '    if (is_inf(x)) return 1;'};
        lower = {'        if (term <= 1e-14 * series)';
            '          return exp(log_factor - log(a) + log(series));'};
        upper = '          return -expm1(log_factor + log(fraction));';
        failure = '    reject("Gamma 17 CDF did not converge at shape ", a, " and argument ", x);';
    end
    copula_fun = [head; {
        '    log_factor = a * log(x) - x - lgamma(a);'
        '    if (x < a + 1) {'
        '      real term = 1;'
        '      real series = 1;'
        '      for (j in 1:10000) {'
        '        term *= x / (a + j);'
        '        series += term;'
        }; lower; {
        '      }'
        '    } else {'
        '      real b = x + 1 - a;'
        '      real c = 1e100;'
        '      real d = inv(b);'
        '      real fraction = d;'
        '      for (j in 1:10000) {'
        '        real coeff = j * (a - j);'
        '        real step;'
        '        b += 2;'
        '        d = inv(b + coeff * d);'
        '        c = b + coeff / c;'
        '        step = d * c;'
        '        fraction *= step;'
        '        if (abs(step - 1) <= 1e-14 && (j >= 64 || abs(sin(pi() * a)) > 1e-6))'
        upper
        '      }'
        '    }'
        failure
        '  }'
        }; copula_fun];
end
end
