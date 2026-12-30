function C = psyrat_gamma_ssrho_stage3(par, rho, orders, need)
%PSYRAT_GAMMA_SSRHO_STAGE3 Variance components for participant G and D (Gamma 21).
%
%   C = psyrat_gamma_ssrho_stage3(par, rho, orders)
%   C = psyrat_gamma_ssrho_stage3(par, rho, orders, need)
%
%Stage 3 of Gamma design 21. For every retained draw and every participant
%it returns the pieces from which the generalizability (G) and dependability
%(D) of that participant's difference score are built. The score is the
%difference between the means of two events over n future trial pairs.
%
%Signal. At the participant's moderator value z, the signal is the
%population variance of the stable person contrast on the observed scale.
%With log-normal person effects (SDs sp, correlation rp), log-normal trial
%effects (SDs st, correlation rt) and population log means alpha(z), the
%expected scores are ey = exp(alpha + (sp.^2 + st.^2)/2), and with
%d = [ey(1), -ey(2)]
%   signal      = d * expm1(sp'*sp .* [1 rp; rp 1]) * d'
%   trial       = d * expm1(st'*st .* [1 rt; rt 1]) * d'
%   interaction = d * (the element-wise product of the two matrices) * d'
%These are the person, trial and person-by-trial variances of the contrast
%of the crossed mean surface.
%
%Error. The participant's own location, residual SDs and residual
%correlation are held fixed. The residual variance of one difference is
%sd(1)^2 + sd(2)^2 - 2*cov, where cov is the within-trial covariance of the
%two events' Gamma residuals AVERAGED OVER FUTURE TRIAL EFFECTS. Averaging
%matters: a trial effect moves both events' means, and with them the Gamma
%shapes, so the covariance at the participant's expected means is a
%different number. The pooled error of a single difference is
%   error = interaction + sd(1)^2 + sd(2)^2 - 2*cov
%and for n pairs G = signal/(signal + error/n) and
%D = signal/(signal + (error + trial)/n). D also counts the shared trial
%main effect.
%
%The covariance integral. For each event the Gamma residual is a function of
%two standard normal coordinates: the trial effect (which sets the mean) and
%the observation's normal score (which sets the quantile). Across the two
%events the trial coordinates correlate rt and the observation coordinates
%correlate rho, the participant's copula correlation. Each event's residual
%is expanded in orthonormal Hermite polynomials of its two coordinates. By
%Mehler's formula the covariance is then the sum over polynomial degrees
%(a for trial, b >= 1 for observation) of the product of the two events'
%coefficients times rt^a * rho^b. The observation degree starts at 1
%because the residual has mean zero given the trial. The expansion is
%truncated at the Hermite order, and two orders are returned so the caller
%can check that the truncation does not matter.
%
%Inputs
% par    - parameters of the retained draws (psyrat_gamma_ssrho_params):
%          alpha, own, sd (D-by-N-by-2), sd_id (D-by-4), sd_trl (D-by-2),
%          cor_p, cor_i (D-by-1).
% rho    - D-by-N participant correlations from stage 2.
% orders - row vector of Hermite orders, for example [16 24].
% need   - optional D-by-N logical. When given, the covariance is computed
%          only where need is true and is NaN elsewhere (used for the
%          higher-order retry of affected participants).
%
%Output: struct C, all D-by-N unless noted
% signal, trial, interaction - contrast variances defined above.
% sumvar - sd(1)^2 + sd(2)^2.
% cov    - D-by-N-by-numel(orders) trial-averaged residual covariance.
% orders - the orders used.
%
%See also PSYRAT_GAMMA_SSRHO_SCORE, PSYRAT_GAMMA_SSRHO_POLICY.

% SPDX-License-Identifier: GPL-3.0-or-later

[D, N] = size(rho);
if nargin < 4 || isempty(need)
    need = true(D, N);
end
C = struct('signal', zeros(D, N), 'trial', zeros(D, N), 'interaction', zeros(D, N), ...
    'sumvar', zeros(D, N), 'cov', nan(D, N, numel(orders)), 'orders', orders);

%Hermite nodes and basis for each order, built once.
basis = cell(1, numel(orders));
for m = 1:numel(orders)
    [basis{m}.x, basis{m}.H] = local_basis(orders(m));
end

for d = 1:D
    alpha = reshape(par.alpha(d, :, :), N, 2);
    own = reshape(par.own(d, :, :), N, 2);
    sd = reshape(par.sd(d, :, :), N, 2);
    sp = par.sd_id(d, 1:2);
    st = par.sd_trl(d, :);
    rp = par.cor_p(d);
    rt = par.cor_i(d);

    %--- Contrast variances of the crossed mean surface ---------------------
    ey = exp(alpha + .5 * (sp.^2 + st.^2));
    pp = expm1((sp' * sp) .* [1 rp; rp 1]);
    tt = expm1((st' * st) .* [1 rt; rt 1]);
    dvec = ey .* [1 -1];
    C.signal(d, :) = sum((dvec * pp) .* dvec, 2);
    C.trial(d, :) = sum((dvec * tt) .* dvec, 2);
    C.interaction(d, :) = sum((dvec * (pp .* tt)) .* dvec, 2);
    C.sumvar(d, :) = sum(sd.^2, 2);

    %--- Trial-averaged residual covariance ---------------------------------
    who = find(need(d, :));
    if isempty(who)
        continue
    end
    for m = 1:numel(orders)
        C.cov(d, who, m) = local_rescov(own(who, :), sd(who, :), st, rt, ...
            rho(d, who)', basis{m});
    end
end
end

function [x, H] = local_basis(n)
%Nodes x and the matrix H(i, k) = He_{k-1}(x_i) * w_i, where He_k are the
%orthonormal (probabilists') Hermite polynomials and w_i the Gauss-Hermite
%probability weights. For a function f of a standard normal coordinate,
%H' * f(x) is the vector of its first n Hermite coefficients.
[x, w] = psyrat_gauss_hermite(n);
P = zeros(n, n);
P(:, 1) = 1;
P(:, 2) = x;
for k = 2:n - 1
    P(:, k + 1) = (x .* P(:, k) - sqrt(k - 1) * P(:, k - 1)) / sqrt(k);
end
H = P .* w;
end

function cov = local_rescov(own, sd, st, rt, rho, B)
%Trial-averaged covariance of the two events' Gamma residuals, for M
%participants at once. own and sd are M-by-2, rho is M-by-1.
M = size(own, 1);
n = numel(B.x);
coeff = cell(1, 2);
for e = 1:2
    %Mean of event e at each trial node (rows: participants, columns: trial
    %nodes), repeated over the observation nodes in the third dimension.
    mu = repmat(exp(own(:, e) + st(e) * B.x'), 1, 1, n);
    node = repmat(reshape(B.x, 1, 1, n), M, n, 1);
    scale = repmat(sd(:, e), 1, n, n);
    noise = local_gamma_noise(node, mu, scale);
    %Coefficients over (trial degree, observation degree), one page per
    %participant: H' * noise_p * H.
    coeff{e} = pagemtimes(pagemtimes(B.H', permute(noise, [2 3 1])), B.H);
end
power = 0:n - 1;
%Sum over the trial degree a, weighted by rt^a; observation degree b >= 1.
terms = coeff{1}(:, 2:end, :) .* coeff{2}(:, 2:end, :) .* (rt .^ power)';
byobs = reshape(sum(terms, 1), n - 1, M)';          % M-by-(n-1), column b
cov = sum(byobs .* (rho .^ power(2:end)), 2);
end

function noise = local_gamma_noise(z, mu, sd)
%Gamma residual at normal score z: the z-quantile of a Gamma with mean mu
%and SD sd, minus its mean. The shorter tail is inverted so that extreme
%nodes keep their precision.
shape = (mu ./ sd).^2;
q = zeros(size(z));
left = z <= 0;
q(left) = gammaincinv(.5 * erfc(-z(left) / sqrt(2)), shape(left));
q(~left) = gammaincinv(.5 * erfc(z(~left) / sqrt(2)), shape(~left), 'upper');
noise = q .* sd.^2 ./ mu - mu;
end
