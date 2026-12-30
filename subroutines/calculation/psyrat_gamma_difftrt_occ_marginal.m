function R = psyrat_gamma_difftrt_occ_marginal(S,nocc,priors,u,opts)
%PSYRAT_GAMMA_DIFFTRT_OCC_MARGINAL Occasion-prior marginals and redraws, Gamma 15/16.
%
%  R = psyrat_gamma_difftrt_occ_marginal(S,nocc,priors,u,opts)
%
%Numerical core of the prior-sensitivity rows of Gamma analyses 15/16. For
%every posterior draw it (1) integrates the two occasion SDs and their
%correlation, theta = (s1, s2, rho), out of the prior of the occasion effects
%under each of several priors on theta, which gives the exact importance
%weight of the draw for a change of that prior, and (2) redraws theta from its
%conditional distribution under each prior. It does not refit anything and it
%draws no random numbers: the uniforms for the redraw are an input.
%
%INPUTS
%  S       N-by-3, one row per posterior draw: [S11 S22 S12] of S = O'*O, where
%          O is that draw's NOCC-by-2 matrix of occasion effects (the generated
%          quantity r_occ: rows are occasions, columns are events).
%          S MUST BE FORMED FROM THE FULL r_occ, level mean included. A
%          statistic of centered effects is not supported under any exponent
%          (section 1c). With two occasions a centered O has rank one, so
%          every draw then comes back with reason 4 and the mistake cannot
%          pass; with three or more occasions the function cannot detect it.
%          An optional fourth column supplies 1 - r^2, r = S12/sqrt(S11*S22),
%          computed by the caller without cancellation as
%            sum over pairs of occasions i < j of (O_i1*O_j2 - O_i2*O_j1)^2,
%            divided by S11*S22
%          (the Cauchy-Binet expansion of det(O'*O); for two occasions it is
%          det(O)^2/(S11*S22)). Without it the function forms
%          (S11*S22 - S12^2)/(S11*S22), whose absolute rounding error is about
%          2e-16. A supplied value must agree with that expression to within
%          1e-6 relative plus 1e-12 (far looser than rounding, far tighter
%          than any mistake such as passing r^2), or the draw gets reason 9.
%  nocc    Number of occasion levels NOCC of the fitted stratum (integer >= 2).
%  priors  1-by-J struct array. Element 1 is the FITTED prior, the others are
%          the alternatives. Fields: family ('halfnormal' or 'halft3'), scale,
%          tail_scale, lkj. Build it with psyrat_gamma_difftrt_occ_prior_set,
%          which reads the stored priors.gamma of the fit.
%  u       N-by-3 uniform numbers strictly inside (0,1), or [] to skip the
%          redraw. They are consumed in the order delta, sigma, rho of the
%          coordinates defined below, not as (s1, s2, rho): u(:,1) is the
%          distribution function of delta, u(:,2) that of sigma given delta
%          (both SDs DECREASE as it grows), u(:,3) that of atanh(rho) given
%          both. The same three numbers serve all J priors of a draw (common
%          random numbers; section 5 says what that implies). They must be
%          independent of S and of the order of the draws, and a caller must
%          not reuse one matrix of uniforms across strata or analyses.
%  opts    Optional struct of numerical settings; see local_defaults and
%          "Quadrature" below. psyrat_gamma_difftrt_occ_marginal('defaults')
%          returns the defaults.
%
%OUTPUT (struct)
%  logm    N-by-J. log m_j(S) with the prior NORMALIZED and the likelihood
%          written without (2*pi)^(-NOCC), the one constant common to all draws
%          and priors:
%            m_j(S) = integral p_j(theta) |Sigma(theta)|^(-NOCC/2)
%                              exp(-trace(Sigma(theta)^-1 S)/2) d theta.
%  logw    N-by-(J-1). logm(:,2:J) - logm(:,1): log importance weights relative
%          to the fitted prior. Because the priors are normalized, the weights
%          have mean 1 under the fitted posterior.
%  theta   N-by-3-by-J. Redraws [s1 s2 rho] from each prior's conditional given
%          S; page 1 is the fitted prior's own conditional, so a caller can
%          compare it with the stored sd_occ and cor_o draws. [] if u is [].
%  quad    Record of the grid and of the self-checks:
%            .shell      N-by-J  mass in the outermost shell of the grid / total
%            .dlogm      N-by-J  log m on the half-resolution grid minus log m
%            .dlogw      N-by-(J-1)  the same change for the log weights
%            .ok         N-by-J  logm finite, shell <= tol_shell and
%                                |dlogm| <= tol_logm
%            .ok_weight  N-by-(J-1)  ok for the fitted prior and for prior j,
%                                and |dlogw| <= tol_logm
%            .reason     N-by-1  0 if the draw was computed, otherwise why not
%                                (codes 1 to 9, listed below)
%            .reason_legend      text of the reason codes (code k is entry k+1)
%            .draw       per-draw grid descriptors (ridge_width,
%                        ridge_fraction, log_vt_max, s_max)
%            .options, .log_norm_sd, .log_norm_lkj, .newton_max_step, .constant
%
%Degenerate draws never raise an error. They return NaN in logm, logw and
%theta with a reason code: 1 nonfinite S, 2 nonpositive diagonal of S, 3 S not
%positive semidefinite, 4 S numerically singular (1 - r^2 below
%opts.one_minus_r2_min, or not computable), 5 nocc below 2, 6 S outside the
%range of the grid, 9 supplied fourth column of S inconsistent with the first
%three. Two codes leave part of the row usable: 7 nonfinite result for at
%least one prior (NaN for that prior, the others are returned), 8 uniforms
%outside (0,1) (logm is returned, theta is NaN).
%A malformed call (wrong sizes, an unknown prior family, an unknown option) is
%a programming error and does raise one.
%
%==========================================================================
%1. WHY THIS IS VALID: THE EMITTED PROGRAM
%==========================================================================
%The names below are those of the program that analyses 15 and 16 fit
%(tests/golden/stan/dynrel_gamma_ls_diff_sserr_trt_onefacet.stan, written by
%psyrat_gamma_trt_cellcoord). The section "Coordinates of the sampler" of
%documentation/gamma_dynamic_twofacet_derivation.md states the same construction
%in prose.
%
%(a) Where sd_occ and L_occ enter. Write Sigma = D L L' D with D = diag(sd_occ)
%and L = L_occ. In the plain model each occasion has a bivariate effect O_o,
%independent N(0, Sigma), added to the log mean of its observations. The
%program does not sample O. It splits O = 1*g' + B*H, with g the level mean, B
%the NOCC-by-(NOCC-1) isometry onto the zero-sum subspace (B'B = I and B'1 = 0)
%and H the NOCC-1 isometric coordinates. For i.i.d. rows, g ~ N(0, Sigma/NOCC)
%and the rows of H ~ N(0, Sigma), all independent. The program integrates both
%parts out analytically. They enter only the population means of the occasions
%(level_total and occasion_contrast, sampled through w_pop):
%  - g enters their average, level_total, whose covariance is Sigma/NOCC plus the
%    parts of the intercepts, trials and trial-by-occasion effects (S_mean);
%  - H enters their contrasts, each N(0, Sigma + S_to/NTRL) (S_contrast), where
%    S_to is the covariance of the trial-by-occasion effects.
%The only other statements that mention sd_occ or L_occ are their definition,
%their prior and generated quantities. In particular the likelihood, the trial-side
%coordinates (S_T holds the trial-by-occasion block but not the occasion block) and
%the cells of a participant around the population means (cell_factor) do not. Both
%analytic steps are convolutions of independent normals, so the sampled density is
%the plain model with O integrated out, and in the plain model
%theta = (sd_occ, L_occ) appears only in p(O | theta) and in its own prior.
%tests/fixtures/gamma_trt/check_equivalence.py checks on the compiled program that
%it states the plain model.
%
%(b) r_occ is a conditional draw of O. Generated quantities draw both parts from
%their Gaussian conditionals given the sampled values and theta: g together with
%the intercepts b, given level_total; each row of H given the same row of
%occasion_contrast. Both are unconditional draws of all summands, corrected by the
%regression on the gap between their sum and the sampled value, which is the exact
%conditional of the summands of a sum of independent normals. The two parts are
%conditionally independent, because level_total and the contrasts are independent
%given theta and enter the cells of the participants separately. r_occ is
%1*g' + B*H. Therefore (theta, r_occ, everything else saved) is a draw from the joint
%posterior of the plain model with O explicit (and with the effects the program
%does not regenerate, such as the trial effects and the interactions, integrated
%out, which does not touch theta). tests/fixtures/gamma_trt/check_redraws.py checks
%on the compiled program, at fixed theta, that r_occ, b, the slopes, r_id and the
%linear predictor have the joint distribution of the plain model.
%
%(c) No centering applies to r_occ. It includes the level mean, so its rows are the
%NOCC unconstrained effects, i.i.d. N(0, Sigma) given
%theta. The sufficient statistic is S = r_occ'*r_occ with the exponent NOCC:
%  p(O | theta) = (2 pi)^(-NOCC) |Sigma|^(-NOCC/2) exp(-trace(Sigma^-1 S)/2).
%(In the split coordinates S = NOCC*g*g' + H'*H, and the two factors
%N(g | 0, Sigma/NOCC) and prod N(H_i | 0, Sigma) multiply to the same
%expression.) S must be formed from the full regenerated r_occ. A statistic of
%the centered effects, H'*H, is NOT a valid substitute, with the exponent
%NOCC - 1 or any other: the level mean g carries its own theta-dependent factor
%N(g | 0, Sigma/NOCC), and g is correlated with the saved coefficients through
%the data (only intercept plus g is identified), so integrating g out leaves a
%factor that depends on theta and on those coefficients jointly. Weights from
%the centered statistic then target a different distribution. (The unit 8a
%review showed it on a toy model with exact enumeration: for example E[O11^2]
%0.115 against an exact 0.163 under half-t(3, 0.50), where the full statistic
%gave 0.164. An earlier version of this header said the exponent NOCC - 1
%would repair it; that was wrong.)
%
%(d) The prior the program states. sd_occ = sd_occ_scale .* sd_occ_unit
%is a fixed rescaling whose Jacobian is a constant, and the sampling statement
%is on sd_occ itself, so for each event k
%  p(s_k) proportional to core(s_k) * exp(-(s_k/c)^4),  s_k > 0,
%with core(s) = exp(-s^2/(2 a^2)) for 'halfnormal' (shipped, a = 0.15) or
%(1 + s^2/(3 a^2))^(-2) for 'halft3', and c the tail scale (shipped,
%c = 1; the program states it as -dot_self(square(sd_occ / c)), the sum of fourth powers). For a 2-by-2
%Cholesky factor, L21 = rho and L22 = sqrt(1 - rho^2). Stan's
%lkj_corr_cholesky(eta) density is prod_{k>=2} L_kk^(K-k+2*eta-2) with respect
%to the free elements of L; for K = 2 that is (1 - rho^2)^(eta-1) with respect
%to d rho (Sigma_12 = L21, so the map from L to the correlation has unit
%Jacobian). The shipped eta is 1, a uniform density on (-1,1). So
%  p(theta) = f(s1) f(s2) (1-rho^2)^(eta-1) / (Z_sd^2 Z_lkj),
%  Z_sd = integral_0^inf core(s) exp(-(s/c)^4) ds,
%  Z_lkj = B(1/2, eta) = sqrt(pi) Gamma(eta)/Gamma(eta + 1/2).
%
%CONSEQUENCE. The joint density of the plain model factorizes as
%p(theta) p(O | theta) R(O, X, data), with X everything else that is saved
%(other hyperparameters, coefficients, person effects) and R free of theta.
%So, for a change of the prior on theta from p to q with everything else held
%fixed: (1) the importance weight of a saved draw of (O, X) is m_q(S)/m_p(S);
%(2) given (O, X) and the data, the conditional of theta under q is
%proportional to q(theta) |Sigma|^(-NOCC/2) exp(-trace(Sigma^-1 S)/2), which
%depends on the draw only through S. A reported quantity that depends on theta
%must be recomputed from a redraw of theta from (2). Applying the weights (1)
%to the STORED theta values is not valid: those were drawn from the conditional
%under p.
%
%What may be kept and what may not. The saved coefficients and person effects
%were generated using the old theta, but only through the level mean g, which
%is part of O; given O they do not depend on theta, so they are kept. Of the
%sampled coordinates w_pop and sd_occ_unit depend on theta when the effects are
%held fixed, so they must be left out of a sensitivity row. PsyRAT reads no
%coordinate as a result.
%
%What "exact" covers. The weight formula involves no approximation of the
%model. It does not remove Monte Carlo error of the fit, the quadrature error
%documented below, or the finite-sample bias of a self-normalized weighted
%mean. The weights use the regenerated r_occ, one auxiliary draw per posterior
%draw, which adds variance but no bias. The support of q must lie within that
%of p; all priors here are positive on the whole parameter space.
%
%WHAT THE CALLER MUST SCREEN, AND WHAT TO EXPECT. This function computes
%weights; it does not judge them. Screening the overlap per prior is the
%caller's job. Three things about these particular weights matter for it.
%  (i) Tail of the weights, by alternative, against a half-normal fitted core
%  of scale b. For large S, m_p(S) falls like exp(-(a1 + a2)/b) (a_k =
%  sqrt(S_kk)), and the density of S under the fitted model is proportional
%  to m_p(S).
%    - The two wide half-t cores (scales 0.50 and 0.35): m_q(S) falls only
%      polynomially, so the log weight grows like (a1 + a2)/b and P(weight > t)
%      falls roughly like 1/t, a Pareto-like tail of index near 1. The variance
%      of these weights is finite only because the quartic factor eventually
%      cuts m_q too, at values of S that no sample of realistic size reaches.
%      It is NOT the data that make it finite.
%    - half-t(3, 0.10): the same tail in the limit, but its small scale keeps
%      the weights modest over the S a sample visits. A weaker case of the
%      above (see the figures in (iii)).
%    - half-normal(0.25): the log weight grows like (a1 + a2)*(1/b - 1/0.25),
%      2.67 per unit against a density falling at 6.67 for b = 0.15, which is
%      a tail index of about 2.5. The variance is finite with or without the
%      quartic factor. Heavier than the fitted prior, not heavy-tailed in the
%      sense of the half-t rows.
%    - half-normal(0.10) and (0.05): narrower than the fitted core, weights
%      bounded; what limits them is overlap when S is large (iii).
%  (ii) Which screen binds, for the two wide half-t rows. Both act, and the
%  Kish effective sample size is the one with the wider margin. In the unit
%  8b statistical review (40 sets of 8,000 independent S drawn from the model
%  under the shipped prior, two occasions, prior-dominated; weight k by a
%  port of psyrat_pareto_khat at a relative efficiency of one; a simulation,
%  not a measurement on real results) the weight k of half-t 0.50 had a
%  median of 0.75 (interquartile range 0.64 to 0.80) and was at or above the
%  usual cut of 0.7 in 70% of the sets, while its Kish effective sample size
%  was below 10% of the draws in 95%. No set failed the k cut without failing
%  Kish, and the k cut caught 28 of the 38 sets that Kish rejected. For
%  half-t 0.35: median k 0.69 (0.60 to 0.72), at or above 0.7 in 38% of the
%  sets, Kish below 10% in 68%. So the k of the weights is informative for
%  these rows and catches most of what Kish rejects for half-t 0.50; a
%  screen on k alone would still pass about a quarter of the half-t 0.50
%  sets that Kish rejects. The three sets of 3,000 draws of this file's own
%  evidence gave k of 0.66 to 0.75 with Kish at 3% to 7% of the draws
%  (design_evidence.json, weight_overlap; a transcription of the loo
%  estimator). (Before 2026-11-19 this paragraph gave those figures with the
%  sign reversed and called k "nearly uninformative": the helper that
%  computed them returned the negative of the estimate.) The Kish effective
%  sample size is itself unstable for these rows: it drops sharply when one
%  draw with a large S enters the sample, so a sample value overstates the
%  overlap until that happens, a borderline pass deserves distrust, and the
%  value is LOWER at 8,000 draws than at 3,000 because a larger sample
%  reaches larger S (medians 3.9 against 6.0 for half-t 0.50).
%  (iii) What to expect. Kish effective sample size as a percentage of the
%  draws on S DRAWN FROM THE MODEL under the shipped fitted prior, at the
%  production size of 8,000 draws, over replicate sets. These are expectations
%  for planning, not measurements on real results. They come from the unit 8a
%  review (its own evaluator; script kish_reps.py with outputs kish_a.txt to
%  kish_d.txt in reviews/unit08a-scratch of the release audit folder), not
%  from this file's port; three sets of 3,000 draws made with the port fall
%  inside the corresponding 3,000-draw distribution of the review.
%  "Prior-dominated" draws theta from the fitted prior, the limit in which the
%  data say nothing about the occasions.
%    Two occasions, prior-dominated, 30 sets:
%                      median   interquartile range   sets below 10%   below 5%
%      half-t 0.50       3.9        1.7 to 7.2            100%            63%
%      half-t 0.35       8.5        4.1 to 13.3            63%            30%
%      half-t 0.10      89            -                     0%
%      half-n 0.25      45            -                     0%
%      half-n 0.10      80            -                     0%
%      half-n 0.05      32            -                     0%
%    Three occasions, prior-dominated, 20 sets: half-t 0.50 below 10% in 100%
%    of the sets (median 2.8), half-t 0.35 in 95% (median 6.0), the other four
%    in none.
%    Two occasions, both occasion SDs fixed at 0.30 and rho = 0, standing in
%    for data that pin them there, 20 sets: half-normal 0.05 below 10% in
%    every set (median 4.3), half-t 0.50 in 25% of the sets, half-t 0.35 in 5%.
%  Reading: with two occasions and little information about the occasion
%  variance, the half-t 0.50 row should be expected to fail a screen of 10% of
%  the draws and the half-t 0.35 row to fail it more often than not; the
%  other four should pass. Half-normal(0.05) fails when the data put the
%  occasion SDs near 0.3.
%
%==========================================================================
%2. REDUCTION OF THE INTEGRAL
%==========================================================================
%Notation: n = NOCC, a_k = sqrt(S_kk), r = S12/(a1 a2), w = sqrt(1 - r^2),
%t_k = a_k/s_k, m = n - 2*eta.
%
%Correlation. With rho = tanh(z), d rho = sech(z)^2 dz, hence
%(1-rho^2)^(eta-1-n/2) d rho = cosh(z)^m dz, and
%  trace(Sigma^-1 S)/2 = cosh(z)^2 (t1^2+t2^2)/2 - sinh(z) cosh(z) r t1 t2
%                      = A/4 + c*cosh(2*(z - z0)),
%  A = t1^2 + t2^2,  c = sqrt(A^2 - 4 r^2 t1^2 t2^2)/4,
%  tanh(2*z0) = 2 r t1 t2 / A.
%With u = 2*(z - z0) the correlation integral is
%  J(c, z0) = (1/2) integral cosh(z0 + u/2)^m exp(-c*cosh(u)) du.
%For m = 0 (two occasions, LKJ shape 1: the shipped default) J = K_0(c), the
%modified Bessel function of the second kind; for integer m >= 0,
%  J = 2^(-m) sum_j nchoosek(m,j) cosh((m-2j) z0) K_{|m-2j|/2}(c).
%The function does not use these closed forms (m need not be a nonnegative
%integer); the tests use them to check the numerical J.
%
%Scales. Put log t1 = sigma + delta/2 and log t2 = sigma - delta/2 (unit
%Jacobian), T = t1*t2 = exp(2*sigma). Then (s1 s2)^(-n) ds1 ds2 =
%(a1 a2)^(1-n) T^(n-1) d sigma d delta, A/4 = (T/2) cosh(delta) and
%  c = (T/2) * g(delta),   g(delta) = sqrt(sinh(delta)^2 + w^2),
%  z0 = sign(r) * (1/4) * log((cosh(delta) + |r|)/(cosh(delta) - |r|)),
%so that
%  m(S) = (a1 a2)^(1-n) / (Z_sd^2 Z_lkj)
%         * integral integral f(a1 e^(-sigma-delta/2)) f(a2 e^(-sigma+delta/2))
%             T^(n-1) exp(-(T/2) cosh(delta)) J(c, z0) d sigma d delta.
%Every quantity above is formed without subtracting nearly equal numbers:
%cosh(delta) - |r| = 2 sinh(delta/2)^2 + (1 - |r|) and 1 - |r| = w^2/(1 + |r|).
%
%Why these coordinates. delta = 0 is the line s2/s1 = a2/a1 on which a
%covariance matrix can align with S. When S is nearly singular (w small) the
%integrand has a ridge there of width w: J behaves like -log(c) for m = 0 and
%c is proportional to sqrt(delta^2 + w^2) near the ridge. With two occasions
%this is common, not exotic: r of S then has an arcsine-type distribution and
%P(1 - r^2 < e) is about 0.64*sqrt(e) under independent events (9% of draws
%have |r| > 0.99, 0.6% have 1 - r^2 < 1e-4). A product grid in (log s1, log s2)
%cannot resolve a diagonal ridge; a grid in delta refined at 0 can.
%
%==========================================================================
%3. QUADRATURE
%==========================================================================
%All three integrals use the trapezoid rule in a transformed variable in which
%the integrand is smooth and decays toward zero at both ends. For an integrand
%that vanishes smoothly at both ends the trapezoid rule converges
%geometrically in the node spacing, which is why halving the grid is an
%informative self-check: if the half-resolution grid is accurate to 1e-3, the
%full grid is accurate to many more digits. The grid is cut where the
%integrand is small, not zero, so this holds only up to what is left at the
%cuts; that part is what the shell check measures, not the half-resolution
%check. The evidence quoted below was measured with a Python port of
%this algorithm (tests/fixtures/gamma_difftrt_occ_marginal/
%prototype_quadrature.py and design_evidence.json) against two independent
%reference computations; MATLAB itself was not run when this was written.
%
%delta (opts.n_delta = 81 nodes on [-R1, R2], R_k = H - log(a_k/s_max); the
%tips are where the two cuts below meet). Nodes are uniform in v, with
%  v(delta) = (1-f)*(delta + R1)/(R1 + R2)
%             + f*(asinh(delta/w) + asinh(R1/w))/(asinh(R1/w) + asinh(R2/w)),
%that is, a uniform density plus a density proportional to
%1/sqrt(delta^2 + w^2), which is uniform in the variable asinh(delta/w) in
%which the ridge is smooth. The fraction f gives opts.ridge_nodes = 1.5 nodes
%per unit of asinh(delta/w), capped at opts.ridge_max_fraction = 0.6. v(delta)
%is inverted by Newton's method started on the convex side of the root, where
%it converges monotonically.
%
%sigma (opts.n_sigma = 49 nodes per delta slice). Within a slice the
%likelihood factor is exactly exp(-vt^2/2) in vt = sqrt(q)*exp(sigma),
%q = cosh(delta) + g(delta), times a power of vt. Features of the integrand
%have a fixed width in vt where the likelihood cuts it off (also when a narrow
%prior fights the likelihood: the peak of exp(-vt^2/2 - const/vt^2) has
%standard deviation 1/2 in vt wherever it sits), and a fixed width in
%log(vt) where the prior cuts it off. Nodes are therefore uniform in
%  y = log(expm1(vt/t0)),  vt = t0*log(1 + exp(y))  (a softplus),
%which is log(vt) for vt << t0 and vt/t0 for vt >> t0 (opts.t0 = 2).
%
%Limits. Upper limit in vt: sqrt(2*tau), with tau solving
%tau - (n-1)*log(tau) = L_lik + its minimum (the likelihood envelope is
%exp(-L_lik) below its peak; opts.L_lik = 36), plus a conflict allowance
%(a1 + a2)/b for the narrowest half-normal scale b in the list: the peak of
%likelihood times a half-normal core lies about that far below the two
%separate maxima, and a cut placed relative to the separate maxima would cut
%into it. Upper limit of each SD: s_max, the largest over the priors of
%tail_scale*L_prior^(1/4) (the quartic factor is exp(-L_prior) there;
%opts.L_prior = 36), or for a half-normal core the smaller of that and
%scale*sqrt(2*(L_prior + (a1+a2)/scale)). One grid serves all priors, so the
%likelihood table is computed once per draw.
%
%Correlation (opts.n_u = 17 nodes on [0, U] per cell). By symmetry of
%exp(-c*cosh(u)) the integral over u is folded onto u >= 0. U solves
%c*(cosh(U) - 1) = L_u (opts.L_u = 30), widened when m is not 0. The grid thus
%adapts to every cell: for large c it spans a narrow Gaussian, for small c
%(large SDs, or the ridge of a nearly singular S) a plateau of half-width
%about log(2*L_u/c) in which rho comes within exp(-U) of +-1.
%
%Error evidence for the defaults (81, 49, 17), Python port, as recorded in
%design_evidence.json. Against the references on 24 values of S (diagonals
%1e-4 to 1, r of S from -0.99 to 0.99 and three nearly singular cases down to
%1 - r^2 = 1e-12, two and three occasions, LKJ shapes 1 and 2, tail scales 1
%and 0.75; 168 marginals): largest error of log m 2.6e-9; largest
%half-resolution change 6.4e-5; largest shell mass 1.5e-14. On 7,000 random S
%(SDs half-normal with scale 0.15, 0.5 or 0.02; two and three occasions;
%49,000 marginals) against a grid of (257, 129, 65) nodes: largest error
%6.4e-9; half-resolution change at most 6.2e-5 when both diagonals of S are at
%most 1 and 3.3e-4 beyond (up to S_kk = 14); none flagged. On 600 nearly
%singular S with 1 - r^2 between 1e-14 and 1e-5: largest error 4.7e-9,
%half-resolution change at most 1.5e-4, none flagged. Smaller grids were tried
%first and rejected on the same inputs (design_evidence.json, rejected_grids):
%with 33 sigma nodes the half-resolution change reached 3.4e-3 for
%half-normal(0.05) at S_kk up to 1 (73 of 21,000 values flagged; 3.2e-4 with
%41 nodes, 2.9e-5 with 49), and with 65 delta nodes it reached 2.0e-3 for
%1 - r^2 below 1e-12 (7 of 931 flagged), although the full-grid error there
%was 5e-8. The correlation rule alone, against the Bessel closed forms: error
%at most 1.1e-8 for c >= 0.05 and 2.2e-6 at c = 1e-3 (m up to 2), 2.8e-5 at
%c = 1e-6 (m = 0 or 1); cells with such small c carry little of the mass,
%which is why the totals above are far more accurate.
%These are measurements on the stated inputs, not bounds.
%
%==========================================================================
%4. SELF-CHECKS (returned, never raised)
%==========================================================================
%Shell mass: the part of the quadrature sum carried by the outermost nodes of
%the three-dimensional grid (first and last node in delta, in sigma and the
%last node in u), relative to the total. Where the integrand decays at least
%geometrically past the boundary, the truncated mass is of the order of the
%shell mass. Default tolerance 1e-6 (opts.tol_shell).
%Resolution: log m recomputed from every other node in each of the three
%dimensions (same limits, twice the spacing), minus log m. Default tolerance
%1e-3 for each log marginal and for each log weight (opts.tol_logm).
%Neither check sees an error common to both grids, such as a wrong S.
%
%==========================================================================
%5. CONDITIONAL REDRAW
%==========================================================================
%A joint draw by three successive inverse-CDF steps, each exact up to the
%quadrature and interpolation described here:
%  (i)   delta from its marginal: the slice integrals at the 81 nodes (density
%        in v), then
%  (ii)  sigma given the drawn delta: the integrand is evaluated afresh at the
%        drawn delta on 49 nodes (density in y), so no interpolation across
%        delta is involved, then
%  (iii) u = 2*(z - z0) given both: 257 nodes on [-U, U] (opts.n_rho),
%        evaluated directly.
%In (i) and (ii) the log density at the nodes is interpolated by the cubic
%through the four nearest nodes onto a grid opts.refine = 8 times finer
%(values more than opts.floor = 60 below the maximum are raised to that level
%first, so that a zero cannot distort the cubic). On the fine grid the density
%is taken as piecewise linear; the distribution function is then piecewise
%quadratic and is inverted in closed form. The error of the piecewise linear
%step is at most h^2*max|f'|/12 in distribution-function units, h the fine
%spacing; the cubic step adds a relative error of the density of order
%(3/128)*H^4*|(log f)''''|, H the node spacing. Measured with the Python port
%on six values of S and seven priors, same uniforms, against grids about four
%times finer: root-mean-square displacement of a redrawn log SD at most 8e-5
%(largest 1.2e-3, at extreme quantiles of step (ii), where the density is
%low); for atanh(rho) at most 1.7e-4 (largest 1.5e-3), both maxima for a
%nearly singular S; mean displacement of a log SD at most 7e-5 in absolute
%value (the review found it positive in each of its cases: a redrawn variance
%high by up to 2e-4 relative). Against the reference distribution functions
%with 20,000 uniforms the largest
%standardized deviation over 855 comparisons was 2.3. Against exact quantiles
%computed independently in R (nested adaptive quadrature and root finding, no
%Monte Carlo error) at 12 fixed uniform triples, six values of S (typical,
%1 - r^2 = 2e-4, 1 - r^2 = 2e-8, S_kk = 1, LKJ shape 2, three occasions) and
%up to seven priors, the port's redraw was within 2.6e-4 in log SD on the
%default grid and within 1e-5 on a grid about four times finer. In atanh(rho)
%it was within 3.3e-4, except 7.9e-4 at 1 - r^2 = 2e-4 (2e-4 on the finer
%grid). That larger figure is not an error of the correlation step: near the
%ridge of a nearly singular S the center z0 of the correlation integrand
%moves by up to 1/(4w) per unit of delta, so a displacement of delta of a few
%1e-5 shows up as several 1e-4 in atanh(rho), while (delta, rho) remains a
%consistent joint draw.
%rho = tanh(z) is clipped to |rho| <= 1 - eps so that a downstream 1 - rho^2
%cannot be exactly zero.
%
%Common random numbers. All J priors of a draw use the same three uniforms,
%and each step is a monotone map of its uniform, so the redraws of a draw are
%positively dependent across priors. That introduces no bias in any row. It
%makes the Monte Carlo error of a DIFFERENCE between two rows smaller than it
%would be with separate uniforms; a standard error of such a difference
%computed as if the rows were independent is therefore too large
%(conservative), and one computed from the per-draw differences is correct.
%The price is on the caller's side: the same matrix of uniforms reused for
%another stratum or analysis would tie their Monte Carlo errors together, so
%each call needs its own uniforms, generated independently of S.
%
%==========================================================================
%6. ASSUMPTIONS AND LIMITS
%==========================================================================
%- The model and its emitted program are as described in section 1. A program
%  in which the occasion SDs enter anything else (for example an occasion term
%  in the residual SD) would invalidate the method, not only this file.
%- Only the two prior families above, a quartic tail factor and an LKJ prior
%  on a 2-by-2 correlation are implemented.
%- Intended for few occasions (the sensitivity rows are shown for two). The
%  exponent m = n - 2*eta enters as cosh(z)^m; very large n is not tested.
%- A draw whose S lies beyond the range that the conflict allowance covers
%  (for example S_kk far above tail_scale^2) is reported through the shell or
%  resolution flag; it is not silently accurate.
%- S is only as good as the stored r_occ. The caller knows from the recorded
%  sampler arguments how many significant digits the stored draws carry; this
%  function cannot. S formed from rounded effects is still positive
%  semidefinite. A relative error d in the effects gives a relative error of
%  order d in S and moves log m by about the same order. It gives a relative
%  error of order d/sqrt(1 - r^2) in 1 - r^2, and log m is NOT insensitive to
%  that in general: at 1 - r^2 = 2e-8 (reference case n2_near_singular_8,
%  half-normal 0.15) multiplying 1 - r^2 by 10 changes log m by -4.9e-4, by
%  0.1 by +1.5e-4, and a 1% error changes it by 1.1e-6; at 1e-12 the first two
%  figures are -3.6e-6 and +1.2e-6 (port; the review obtained the same with
%  its own evaluator). Separately, forming 1 - r^2 with cancellation from
%  exact S, in place of supplying it, changed log m by at most 9e-9 in the
%  port for 1 - r^2 between 1e-14 and 1e-5; that figure concerns the 2e-16
%  rounding of the subtraction only. None of this was measured on real output.
%- A draw with S_kk of order 10 or more sits near the resolution tolerance
%  (half-resolution change 3e-4 at S_kk = 14 in the port's random sets, 9e-4
%  at S = diag(14, 14) in the review). Such draws carry most of the weight of
%  a heavy-core alternative, so a flag there can make the row unavailable.
%- That each stored r_occ is an exact conditional draw of O rests on the program
%  (section 1, with the two checks named there). The tests of this file start
%  from S and cannot see it.
%- The default floor opts.one_minus_r2_min = 1e-14 leaves a draw unusable with
%  probability about 6e-8 under independent events and two occasions.
%- No random numbers are generated here and the global stream is not touched.
%
%Base MATLAB only (no toolbox functions).
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%---- service calls used by the tests ---------------------------------------
%psyrat_gamma_difftrt_occ_marginal('defaults') returns the default options.
%psyrat_gamma_difftrt_occ_marginal('corr_integral',c,z0,m,opts) returns the
%numerical correlation integral J(c,z0) for exponent m on the same per-cell
%grid the main computation uses: fields logJ (full grid), logJ_coarse (every
%other node), end_fraction (share of the last node) and half_width (U).
if ischar(S) || (isstring(S) && isscalar(S))
    switch lower(char(S))
        case 'defaults'
            R = local_defaults();
        case 'corr_integral'
            if nargin < 5, opts = struct(); end
            o = local_options(opts);
            c = nocc; z0 = priors; mexp = u;
            if ~isnumeric(c) || ~isreal(c) || ~iscolumn(c) || ~isequal(size(c),size(z0)) || ...
                    ~isnumeric(mexp) || ~isscalar(mexp)
                error('psyrat:gammaDiffTrtOccMarginal:input', ...
                    'corr_integral expects column vectors c and z0 of equal size and a scalar exponent.');
            end
            [Jhat,cratio,endf,U] = local_corr_integral(c,z0,mexp,o.n_u,o.L_u,2);
            logcosh = abs(z0) + log1p(exp(-2*abs(z0))) - log(2);
            R = struct('logJ',mexp*logcosh - c + log(Jhat), ...
                'logJ_coarse',mexp*logcosh - c + log(Jhat.*cratio), ...
                'end_fraction',endf,'half_width',U);
        otherwise
            error('psyrat:gammaDiffTrtOccMarginal:input', ...
                'Unknown service call ''%s''.',char(S));
    end
    return;
end

%---- arguments --------------------------------------------------------------
if nargin < 4, u = []; end
if nargin < 5, opts = struct(); end
o = local_options(opts);
if ~isnumeric(S) || ~isreal(S) || ~ismatrix(S) || ~any(size(S,2) == [3 4])
    error('psyrat:gammaDiffTrtOccMarginal:input', ...
        'S must be a real N-by-3 matrix [S11 S22 S12], or N-by-4 with 1 - r^2 as the fourth column.');
end
S = double(S);
N = size(S,1);
if ~isnumeric(nocc) || ~isreal(nocc) || ~isscalar(nocc) || ~isfinite(nocc) || nocc ~= round(nocc)
    error('psyrat:gammaDiffTrtOccMarginal:input', ...
        'nocc must be a finite integer scalar.');
end
n = double(nocc);
priors = local_check_priors(priors);
J = numel(priors);
do_draw = ~isequal(size(u),[0 0]);                % only the literal [] skips the redraw
if do_draw && (~isnumeric(u) || ~isreal(u) || ~isequal(size(u),[N 3]))
    error('psyrat:gammaDiffTrtOccMarginal:input', ...
        'u must be [] or a real N-by-3 matrix with one row per row of S.');
end

nd = o.n_delta; ns = o.n_sigma;

%---- outputs, filled with NaN until computed --------------------------------
logm  = NaN(N,J);
shell = NaN(N,J);
dlogm = NaN(N,J);
if do_draw, theta = NaN(N,3,J); else, theta = []; end
reason = zeros(N,1);

%---- classify the draws -----------------------------------------------------
%The order matters: each draw keeps the first reason that applies.
S11 = S(:,1); S22 = S(:,2); S12 = S(:,3);
computed = (S11.*S22 - S12.^2)./(S11.*S22);      % 1 - r^2; NaN or Inf if a diagonal is 0
if size(S,2) == 4
    omr2 = S(:,4);                               % 1 - r^2 supplied by the caller
else
    omr2 = computed;
end
reason(~all(isfinite(S),2)) = 1;
reason(reason == 0 & ~(S11 > 0 & S22 > 0)) = 2;
if size(S,2) == 4
    %A supplied 1 - r^2 must agree with the first three columns. The computed
    %value is off by about 2e-16 in absolute terms, so 1e-12 absolute plus 1e-6
    %relative never rejects a correct value and always rejects a wrong column.
    reason(reason == 0 & ~(abs(omr2 - computed) <= 1e-6*abs(computed) + 1e-12)) = 9;
end
reason(reason == 0 & omr2 < -o.psd_tol) = 3;
reason(reason == 0 & ~(omr2 >= o.one_minus_r2_min)) = 4;   % also catches NaN
if n < 2
    reason(reason == 0) = 5;
end

%---- constants of the priors ------------------------------------------------
%Normalizers, so that logm refers to proper densities (section 1d).
lz_sd = zeros(1,J); lz_lkj = zeros(1,J);
for j = 1:J
    lz_sd(j)  = local_log_norm_sd(priors(j).family,priors(j).scale,priors(j).tail_scale,o.L_prior);
    lz_lkj(j) = 0.5*log(pi) + gammaln(priors(j).lkj) - gammaln(priors(j).lkj + 0.5);
end
%Priors that share an LKJ shape share the likelihood table.
[lkj_values,~,lkj_group] = unique([priors.lkj]);

%---- per-draw limits of the grid (section 3, "Limits") ----------------------
a1 = ones(N,1); a2 = ones(N,1);                  % placeholders for unusable draws
use = reason == 0;
a1(use) = sqrt(S11(use)); a2(use) = sqrt(S22(use));
is_hn = strcmp({priors.family},'halfnormal');
if any(is_hn)
    conflict = (a1 + a2)/min([priors(is_hn).scale]);
else
    conflict = zeros(N,1);
end
if n >= 2
    Hall = 0.5*log(2*(local_tau_hi(n,o.L_lik) + conflict));   % log of the largest vt
else
    Hall = NaN(N,1);
end
smax_all = zeros(N,1);
for j = 1:J
    up = priors(j).tail_scale*o.L_prior^0.25*ones(N,1);
    if is_hn(j)
        up = min(up,priors(j).scale*sqrt(2*(o.L_prior + (a1 + a2)/priors(j).scale)));
    end
    smax_all = max(smax_all,up);
end
%Both half-ranges of delta must be positive, or the grid is empty: S is then
%so large that even the largest SD the priors allow is beyond the likelihood.
reason(reason == 0 & ~(Hall - log(a1./smax_all) > 0 & Hall - log(a2./smax_all) > 0)) = 6;

if do_draw
    ubad = ~all(u > 0 & u < 1,2);                % also true for NaN
else
    ubad = false(N,1);
end

%---- fixed pieces of the grid -----------------------------------------------
vnode = (0:nd-1)/(nd-1);                         % 1 x nd, uniform in v
frac  = (0:ns-1)/(ns-1);                         % 1 x ns, uniform in y within a slice
frac3 = reshape(frac,1,1,ns);
twd  = ones(1,nd); twd([1 nd]) = 0.5;            % trapezoid end weights
tws3 = ones(1,1,ns); tws3([1 ns]) = 0.5;
ndc = (nd+1)/2; nsc = (ns+1)/2;                  % half-resolution node counts
twdc  = ones(1,ndc); twdc([1 ndc]) = 0.5;
twsc3 = ones(1,1,nsc); twsc3([1 nsc]) = 0.5;
urow = 2*(0:o.n_rho-1)/(o.n_rho-1) - 1;          % 1 x n_rho, uniform on [-1,1]

valid = find(reason == 0);
newton_max_step = 0;
wall = NaN(N,1); fall = NaN(N,1);                % per-draw grid descriptors

%---- main loop over chunks of draws -----------------------------------------
%Array layout inside a chunk of B draws: draws along dimension 1, delta nodes
%along 2, sigma nodes along 3, correlation nodes along 4. Every operation is
%elementwise along dimension 1 with one exception: the Newton iteration for
%the delta nodes stops when the largest step in the chunk is below 1e-13, so
%a draw can get one more or one fewer step depending on its chunk. The chunk
%size therefore changes memory use and the results only at rounding level.
for a = 1:o.chunk:numel(valid)
    ix = valid(a:min(a + o.chunk - 1,numel(valid)));
    B  = numel(ix);
    A1 = a1(ix); A2 = a2(ix);                    % B x 1
    w    = sqrt(omr2(ix));                       % width of the ridge
    absr = sqrt(max(1 - w.^2,0));                % |r|
    omr  = w.^2./(1 + absr);                     % 1 - |r| without cancellation
    sgn  = ones(B,1); sgn(S12(ix) < 0) = -1;
    H    = Hall(ix); smax = smax_all(ix);
    lo1  = log(A1./smax); lo2 = log(A2./smax);   % lower limits of log t1, log t2
    R1   = H - lo1; R2 = H - lo2;                % delta runs over [-R1, R2]

    %delta nodes: uniform density plus a density uniform in asinh(delta/w)
    b1 = asinh(R1./w); b2 = asinh(R2./w);
    f  = min(o.ridge_max_fraction,o.ridge_nodes*(b1 + b2)/(nd - 1));
    [delta,step] = local_delta_of_v(repmat(vnode,B,1),R1,R2,w,f,b1,b2);   % B x nd
    newton_max_step = max(newton_max_step,step);
    ddv = 1./((1 - f)./(R1 + R2) + f./((b1 + b2).*sqrt(delta.^2 + w.^2)));  % d delta / d v
    wd  = twd.*ddv/(nd - 1);                     % quadrature weights in delta
    wall(ix) = w; fall(ix) = f;

    %sigma nodes of every slice, uniform in the softplus variable y
    [ylo,len,q,ch,g,z0] = local_geometry(delta,w,absr,omr,sgn,lo1,lo2,H,o.t0);
    [sig,dsdy] = local_sigma_of_y(ylo + len.*frac3,q,o.t0);   % B x nd x ns
    hs = len/(ns - 1);                           % spacing in y, B x nd

    %the two SDs at every node, and the powers the priors need
    s1sq = (A1.*exp(-(sig + 0.5*delta))).^2;
    s2sq = (A2.*exp(-(sig - 0.5*delta))).^2;
    q2 = s1sq + s2sq;
    q4 = s1sq.^2 + s2sq.^2;

    for e = 1:numel(lkj_values)
        mexp = n - 2*lkj_values(e);              % exponent of cosh(z)
        %log of T^(n-1) exp(-(T/2) cosh(delta)) J(c,z0) at every node, and the
        %two inner self-check tables (half-resolution ratio, end-node share)
        [LT,cratio,endf] = local_table(sig,ch,g,z0,n,mexp,o.n_u,o.L_u,4);

        for j = reshape(find(lkj_group == e),1,[])
            fam = priors(j).family; sc = priors(j).scale; tail = priors(j).tail_scale;
            %log integrand, then exponentiate relative to its maximum. The
            %half-t core is a bounded algebraic factor and is applied after
            %the exponential; the half-normal core goes into the exponent.
            Ej = LT - q4/tail^4;
            if strcmp(fam,'halfnormal')
                Ej = Ej - q2/(2*sc^2);
                mx = max(Ej,[],[2 3]);
                P  = exp(Ej - mx).*dsdy;
            else
                mx = max(Ej,[],[2 3]);
                k3 = 3*sc^2;
                P  = exp(Ej - mx).*dsdy./((1 + s1sq/k3).*(1 + s2sq/k3)).^2;
            end
            D   = hs.*sum(P.*tws3,3);            % slice integrals over sigma, B x nd
            tot = sum(wd.*D,2);                  % B x 1
            logm(ix,j) = mx + log(tot) + (1 - n)*log(A1.*A2) - 2*lz_sd(j) - lz_lkj(j);

            %half-resolution grid: every other node in delta, sigma and u
            Pc   = P(:,1:2:nd,1:2:ns).*cratio(:,1:2:nd,1:2:ns);
            Dc   = 2*hs(:,1:2:nd).*sum(Pc.*twsc3,3);
            totc = sum(twdc.*ddv(:,1:2:nd)*(2/(nd - 1)).*Dc,2);
            dlogm(ix,j) = log(totc) - log(tot);

            %mass in the outermost shell: the two end nodes in sigma, the last
            %node in u at interior sigma nodes, and the two end slices in delta
            edge  = 0.5*hs.*(P(:,:,1) + P(:,:,ns));
            inend = hs.*sum(P(:,:,2:ns-1).*endf(:,:,2:ns-1),3);
            sh = sum(wd.*(edge + inend),2) ...
                + wd(:,1).*(D(:,1) - edge(:,1) - inend(:,1)) ...
                + wd(:,nd).*(D(:,nd) - edge(:,nd) - inend(:,nd));
            shell(ix,j) = sh./tot;

            if ~do_draw, continue; end
            %---- conditional redraw under prior j (section 5) ----------------
            uu = u(ix,:);
            %(i) delta: density in v at the nodes is ddv.*D
            vstar = local_inverse_cdf(log(ddv.*D),uu(:,1),o.refine,o.floor);
            dstar = local_delta_of_v(vstar,R1,R2,w,f,b1,b2);          % B x 1
            %(ii) sigma given delta: the integrand afresh on the drawn slice
            [ylo2,len2,qs,ch2,g2,z02] = local_geometry(dstar,w,absr,omr,sgn,lo1,lo2,H,o.t0);
            [sg2,dsdy2] = local_sigma_of_y(ylo2 + len2.*frac,qs,o.t0);  % B x ns
            LT2 = local_table(sg2,ch2,g2,z02,n,mexp,o.n_u,o.L_u,3);
            p1 = A1.*exp(-(sg2 + 0.5*dstar)); p2 = A2.*exp(-(sg2 - 0.5*dstar));
            l2 = LT2 - (p1.^4 + p2.^4)/tail^4 + local_log_core(p1,fam,sc) ...
                + local_log_core(p2,fam,sc) + log(dsdy2);
            fstar = local_inverse_cdf(l2,uu(:,2),o.refine,o.floor);
            sstar = local_sigma_of_y(ylo2 + len2.*fstar,qs,o.t0);     % B x 1
            %(iii) u = 2*(z - z0) given both, on a two-sided grid
            cst = 0.5*exp(2*sstar).*g2;
            U   = local_u_range(cst,mexp,o.L_u);
            Eu  = exp(U.*urow);                                       % exp(u), B x n_rho
            l3  = -cst.*(Eu - 1).^2./(2*Eu);                          % -c*(cosh(u) - 1)
            if mexp ~= 0
                %cosh(z0 + u/2)/cosh(z0) = p*exp(u/2) + (1-p)*exp(-u/2)
                pp = 1./(1 + exp(-2*z02)); rE = sqrt(Eu);
                l3 = l3 + mexp*log(pp.*rE + (1./(1 + exp(2*z02)))./rE);
            end
            ustar = U.*(2*local_inverse_cdf(l3,uu(:,3),1,700) - 1);
            zstar = z02 + 0.5*ustar;
            rho = max(min(tanh(zstar),1 - eps),-(1 - eps));
            rho(isnan(zstar)) = NaN;             % max and min would hide a NaN
            th = [A1.*exp(-(sstar + 0.5*dstar)), A2.*exp(-(sstar - 0.5*dstar)), rho];
            th(ubad(ix),:) = NaN;
            theta(ix,:,j) = th;
        end
    end
end

%---- flags and the record ---------------------------------------------------
%A nonfinite marginal (overflow in an extreme input) is reported as NaN, and
%nothing is drawn for that draw and prior.
bad = ~isfinite(logm);
logm(bad) = NaN;
if do_draw
    for j = 1:J
        theta(bad(:,j),:,j) = NaN;
    end
end
reason(reason == 0 & any(bad,2)) = 7;
reason(reason == 0 & ubad) = 8;
logw  = logm(:,2:J) - logm(:,1);
dlogw = dlogm(:,2:J) - dlogm(:,1);
ok = isfinite(logm) & shell <= o.tol_shell & abs(dlogm) <= o.tol_logm;
ok_weight = ok(:,2:J) & ok(:,1) & abs(dlogw) <= o.tol_logm;

quad = struct();
quad.shell = shell;
quad.dlogm = dlogm;
quad.dlogw = dlogw;
quad.ok = ok;
quad.ok_weight = ok_weight;
quad.reason = reason;
quad.reason_legend = {'computed'; 'nonfinite S'; 'nonpositive diagonal of S'; ...
    'S not positive semidefinite'; 'S numerically singular'; 'nocc below 2'; ...
    'S outside the range of the grid'; 'nonfinite result'; ...
    'uniforms outside (0,1): theta not drawn'; ...
    'fourth column of S inconsistent with the first three'};
%Per-draw descriptors of the grid (N-by-1 each): ridge width w = sqrt(1-r^2),
%fraction f of the delta nodes given to the ridge, log of the largest vt, and
%the largest SD on the grid. NaN in the first two for draws not computed.
quad.draw = struct('ridge_width',wall,'ridge_fraction',fall, ...
    'log_vt_max',Hall,'s_max',smax_all);
quad.options = o;
quad.log_norm_sd = lz_sd;
quad.log_norm_lkj = lz_lkj;
quad.newton_max_step = newton_max_step;
quad.constant = 'logm omits -nocc*log(2*pi), common to all draws and priors';

R = struct('logm',logm,'logw',logw,'theta',theta,'quad',quad);
end

%=============================================================================
% Local functions
%=============================================================================

function o = local_defaults()
%Default numerical settings. Every value is discussed in section 3 to 5 of the
%header; the node counts are odd so that "every other node" keeps both ends.
o = struct();
o.n_delta = 81;             % nodes in delta (half resolution: 41)
o.n_sigma = 49;             % nodes in sigma per delta slice (half resolution: 25)
o.n_u     = 17;             % nodes in u on [0,U] per cell (half resolution: 9)
o.L_lik   = 36;             % likelihood envelope cut, exp(-36) = 2e-16
o.L_prior = 36;             % prior cut, exp(-36)
o.L_u     = 30;             % cut of exp(-c*(cosh(u)-1)), exp(-30) = 9e-14
o.ridge_nodes = 1.5;        % delta nodes per unit of asinh(delta/w)
o.ridge_max_fraction = 0.6; % at most this share of the delta nodes on the ridge
o.t0      = 2;              % softplus scale: log spacing below, linear above
o.refine  = 8;              % refinement of the node grid in the redraw
o.n_rho   = 257;            % nodes of the two-sided correlation grid in the redraw
o.floor   = 60;             % log densities are floored this far below the maximum
o.tol_shell = 1e-6;         % flag: shell mass / total
o.tol_logm  = 1e-3;         % flag: half-resolution change of log m and of log w
o.one_minus_r2_min = 1e-14; % below this 1 - r^2, S is treated as singular
o.psd_tol = 1e-12;          % 1 - r^2 below -psd_tol: S is not positive semidefinite
o.chunk   = 32;             % draws per vectorized block (memory only)
end

function o = local_options(opts)
%Merge user settings into the defaults and validate them.
o = local_defaults();
if isempty(opts), return; end
if ~isstruct(opts) || ~isscalar(opts)
    error('psyrat:gammaDiffTrtOccMarginal:options','opts must be a scalar struct.');
end
names = fieldnames(opts);
for k = 1:numel(names)
    if ~isfield(o,names{k})
        error('psyrat:gammaDiffTrtOccMarginal:options','Unknown option ''%s''.',names{k});
    end
    v = opts.(names{k});
    if ~isnumeric(v) || ~isreal(v) || ~isscalar(v) || ~isfinite(v)
        error('psyrat:gammaDiffTrtOccMarginal:options', ...
            'Option ''%s'' must be a finite real scalar.',names{k});
    end
    o.(names{k}) = double(v);
end
odd = @(v,lo) v == round(v) && v >= lo && mod(v,2) == 1;
if ~odd(o.n_delta,9) || ~odd(o.n_sigma,9) || ~odd(o.n_u,5) || ~odd(o.n_rho,5)
    error('psyrat:gammaDiffTrtOccMarginal:options', ...
        'n_delta and n_sigma must be odd integers of at least 9; n_u and n_rho odd integers of at least 5.');
end
if o.refine ~= round(o.refine) || o.refine < 1 || o.chunk ~= round(o.chunk) || o.chunk < 1
    error('psyrat:gammaDiffTrtOccMarginal:options','refine and chunk must be positive integers.');
end
if ~(o.L_lik > 0 && o.L_prior > 0 && o.L_u > 0 && o.ridge_nodes > 0 && o.t0 > 0 && ...
        o.ridge_max_fraction > 0 && o.ridge_max_fraction < 1 && o.floor > 0 && ...
        o.tol_shell > 0 && o.tol_logm > 0 && o.one_minus_r2_min > 0 && o.psd_tol >= 0)
    error('psyrat:gammaDiffTrtOccMarginal:options','An option is outside its valid range.');
end
end

function priors = local_check_priors(priors)
%Validate the prior list; returns it as a row with lower-case char families.
need = {'family','scale','tail_scale','lkj'};
if ~isstruct(priors) || isempty(priors) || ~all(isfield(priors,need))
    error('psyrat:gammaDiffTrtOccMarginal:prior', ...
        'priors must be a nonempty struct array with fields family, scale, tail_scale and lkj.');
end
priors = reshape(priors,1,[]);
for j = 1:numel(priors)
    fam = priors(j).family;
    if isstring(fam) && isscalar(fam), fam = char(fam); end
    if ~ischar(fam) || ~isrow(fam) || ~any(strcmpi(fam,{'halfnormal','halft3'}))
        error('psyrat:gammaDiffTrtOccMarginal:prior', ...
            'priors(%d).family must be ''halfnormal'' or ''halft3''.',j);
    end
    priors(j).family = lower(fam);
    for name = {'scale','tail_scale','lkj'}
        v = priors(j).(name{1});
        if ~isnumeric(v) || ~isreal(v) || ~isscalar(v) || ~isfinite(v) || v <= 0
            error('psyrat:gammaDiffTrtOccMarginal:prior', ...
                'priors(%d).%s must be a finite positive scalar.',j,name{1});
        end
        priors(j).(name{1}) = double(v);
    end
end
end

function lc = local_log_core(s,family,scale)
%Log of the unnormalized core density of one occasion SD (section 1d).
if strcmp(family,'halfnormal')
    lc = -0.5*(s/scale).^2;
else                                             % 'halft3'
    lc = -2*log1p((s/scale).^2/3);
end
end

function lz = local_log_norm_sd(family,scale,tail,L_prior)
%log of integral_0^inf core(s) exp(-(s/tail)^4) ds.
%Trapezoid rule in x = log(s) on 2001 nodes over 40 log units ending where the
%integrand is below exp(-2*L_prior). The integrand s*core*tail-factor is
%smooth in x and vanishes at both ends (as exp(x) on the left), so the rule is
%accurate to rounding: the spacing 0.02 is far below the width of any feature.
up = tail*(2*L_prior)^0.25;
if strcmp(family,'halfnormal')
    up = min(up,scale*sqrt(4*L_prior));
end
x = log(up) - 40 + 40*(0:2000)/2000;
s = exp(x);
fx = exp(local_log_core(s,family,scale) - (s/tail).^4 + x);
lz = log((40/2000)*(sum(fx) - 0.5*(fx(1) + fx(end))));
end

function tau = local_tau_hi(n,L)
%Largest tau = vt^2/2 kept by the grid. Within a delta slice the likelihood
%envelope is tau^(n-1)*exp(-tau) up to a constant; it peaks at tau = n-1. The
%cut is where it has fallen by exp(-L) from the peak:
%  tau - (n-1)*log(tau) = L + (n-1)*(1 - log(n-1)),   tau > n-1.
%Fixed-point iteration tau <- rhs + (n-1)*log(tau), a contraction for
%tau > n-1 (its derivative is (n-1)/tau < 1), started above the root.
k = n - 1;
rhs = L;
if k > 0
    rhs = L + k*(1 - log(k));
end
tau = max(k,1) + L;
for it = 1:200
    tau = rhs + k*log(tau);
end
end

function [delta,maxstep] = local_delta_of_v(v,R1,R2,w,f,b1,b2)
%Invert v = (1-f)*(delta+R1)/(R1+R2) + f*(asinh(delta/w)+b1)/(b1+b2) for delta.
%v is B-by-K (values in [0,1]); the other arguments are B-by-1.
%
%The map is odd-symmetric about delta = 0 after swapping (R1,b1) with (R2,b2)
%and v with 1-v, so every element is solved on the side delta >= 0 of its own
%(possibly mirrored) problem, in the variable y = asinh(delta/w) >= 0:
%  G(y) = (1-f)*(w*sinh(y) + Ra)/R + f*(y + ba)/bt - vt = 0.
%G is increasing and convex for y >= 0, so Newton's method started at or above
%the root decreases monotonically to it. Three upper bounds of the root are
%available in closed form (solve with the sinh term frozen at 0, solve with the
%y term frozen at 0, and the end of the interval); the smallest is the start.
R  = R1 + R2; bt = b1 + b2;
v0 = (1 - f).*R1./R + f.*b1./bt;                 % v at delta = 0
side = v >= v0;                                  % true: delta >= 0
vt = v; vt(~side) = 1 - v(~side);
Ra = side.*R1 + (~side).*R2;
ba = side.*b1 + (~side).*b2;
bb = side.*b2 + (~side).*b1;
yL = bt.*(vt - (1 - f).*Ra./R)./f - ba;
yU = asinh(max(R.*(vt - f.*ba./bt)./(1 - f) - Ra,0)./w);
y  = max(min(min(yL,yU),bb),0);
maxstep = Inf;
for it = 1:60
    G  = (1 - f).*(w.*sinh(y) + Ra)./R + f.*(y + ba)./bt - vt;
    dG = (1 - f).*w.*cosh(y)./R + f./bt;
    step = G./dG;
    y = max(y - step,0);
    maxstep = max(abs(step(:)));
    if maxstep < 1e-13, break; end
end
delta = (2*side - 1).*w.*sinh(y);
end

function [ylo,len,q,ch,g,z0] = local_geometry(delta,w,absr,omr,sgn,lo1,lo2,H,t0)
%Quantities of the delta slices (delta is B-by-K, the rest B-by-1).
%  g   = sqrt(sinh(delta)^2 + w^2), so that c = (T/2)*g
%  q   = cosh(delta) + g, so that vt = sqrt(q)*exp(sigma)
%  ylo, len: the slice runs over y in [ylo, ylo+len], y = log(expm1(vt/t0)).
%       Lower end: both SDs at most s_max, i.e. log t1 >= lo1 and log t2 >= lo2.
%       Upper end: vt = exp(H). len = 0 where the two meet (the tips).
%  z0  = center of the correlation integrand, atanh(r/cosh(delta))/2
sh = sinh(delta); ch = cosh(delta);
g  = sqrt(sh.^2 + w.^2);
q  = ch + g;
slo = max(lo1 - 0.5*delta,lo2 + 0.5*delta);      % lower limit of sigma
ylo = log(expm1(sqrt(q).*exp(slo)/t0));
len = max(log(expm1(exp(H)/t0)) - ylo,0);
z0  = sgn.*0.25.*log((ch + absr)./(2*sinh(0.5*delta).^2 + omr));
end

function [sig,dsdy] = local_sigma_of_y(y,q,t0)
%sigma and d sigma/d y on the softplus map vt = t0*log(1 + exp(y)),
%sigma = log(vt) - log(q)/2.
ey = exp(y);
sp = log1p(ey);                                  % vt/t0
sig  = log(t0*sp) - 0.5*log(q);
dsdy = ey./((1 + ey).*sp);
end

function U = local_u_range(c,mexp,L_u)
%Half-width of the u grid: c*(cosh(U) - 1) = L_u, i.e. U = acosh(1 + L_u/c),
%written as log1p so that a large c (small L_u/c) loses no digits. For m ~= 0
%the factor cosh(z0 + u/2)^m grows at most like exp(|m|*u/2), so the cut is
%taken |m|*U deeper (twice what the bound needs).
y0 = L_u./c;
U  = log1p(y0 + sqrt(y0.*(y0 + 2)));
if mexp ~= 0
    y1 = (L_u + abs(mexp)*U)./c;
    U  = log1p(y1 + sqrt(y1.*(y1 + 2)));
end
end

function [Jhat,cratio,endf,U] = local_corr_integral(c,z0,mexp,n_u,L_u,dim)
%Scaled correlation integral by the trapezoid rule on [0,U], nodes along
%dimension dim (which must be the first dimension beyond those of c):
%  J(c,z0) = cosh(z0)^m * exp(-c) * Jhat,
%  Jhat = integral_0^inf G(u) exp(-c*(cosh(u) - 1)) du,
%  G(u) = [ (cosh(z0+u/2)/cosh(z0))^m + (cosh(z0-u/2)/cosh(z0))^m ]/2.
%The scaling keeps Jhat of order 1 for every c (no underflow for large c).
%cratio is the half-resolution value over Jhat; endf the share of the last
%node. cosh(u) - 1 = (E-1)^2/(2E) with E = exp(u) avoids the cancellation of
%cosh(u) - 1 at small u, and cosh(z0 +- u/2)/cosh(z0) = p*E^(+-1/2) +
%(1-p)*E^(-+1/2) with p = (1 + tanh(z0))/2 has only positive terms.
U  = local_u_range(c,mexp,L_u);
hu = U/(n_u - 1);
E  = exp(hu.*reshape(0:n_u-1,[ones(1,dim-1) n_u]));
arg = -c.*(E - 1).^2./(2*E);
if mexp == 0
    term = exp(arg);
else
    rE = sqrt(E);
    p  = 1./(1 + exp(-2*z0));                    % (1 + tanh(z0))/2
    pc = 1./(1 + exp(2*z0));                     % (1 - tanh(z0))/2
    term = 0.5*(exp(mexp*log(p.*rE + pc./rE) + arg) + exp(mexp*log(pc.*rE + p./rE) + arg));
end
idx = repmat({':'},1,dim);
idx{dim} = 1;       first = term(idx{:});
idx{dim} = n_u;     last  = term(idx{:});
idx{dim} = 1:2:n_u; odd   = sum(term(idx{:}),dim);
full = sum(term,dim) - 0.5*(first + last);       % trapezoid sum / spacing
Jhat = hu.*full;
cratio = 2*(odd - 0.5*(first + last))./full;
endf = 0.5*last./full;
end

function [LT,cratio,endf] = local_table(sig,ch,g,z0,n,mexp,n_u,L_u,dim)
%log of T^(n-1) * exp(-(T/2)*cosh(delta)) * J(c,z0) at the nodes sig, with
%T = exp(2*sigma) and c = (T/2)*g, and the two inner self-check tables.
T = exp(2*sig);
c = 0.5*T.*g;
[Jhat,cratio,endf] = local_corr_integral(c,z0,mexp,n_u,L_u,dim);
LT = 2*(n - 1)*sig - 0.5*T.*ch - c + log(Jhat);
if mexp ~= 0
    az = abs(z0);
    LT = LT + mexp*(az + log1p(exp(-2*az)) - log(2));      % m*log(cosh(z0))
end
end

function pos = local_inverse_cdf(logf,u,refine,floor_)
%Quantile of a one-dimensional density given by its log at n uniformly spaced
%nodes (columns) for each draw (rows). Returns the position of the u-quantile
%as a fraction in [0,1] of the node range. See section 5 of the header.
[N,n] = size(logf);
lf = max(logf,max(logf,[],2) - floor_);          % also turns log(0) into a finite floor
if refine > 1
    %cubic through the four nearest nodes, onto a grid refine times finer
    nf = (n - 1)*refine + 1;
    p  = (0:nf-1)/refine;                        % fine positions in node units, 0..n-1
    st = min(max(floor(p) - 1,0),n - 4);         % zero-based first node of the stencil
    t  = p - st;                                 % 0 <= t <= 3
    W0 = -(t - 1).*(t - 2).*(t - 3)/6;
    W1 =  t.*(t - 2).*(t - 3)/2;
    W2 = -t.*(t - 1).*(t - 3)/2;
    W3 =  t.*(t - 1).*(t - 2)/6;
    lf = lf(:,st+1).*W0 + lf(:,st+2).*W1 + lf(:,st+3).*W2 + lf(:,st+4).*W3;
else
    nf = n;
end
d = exp(lf - max(lf,[],2));                      % density up to a constant
mass = 0.5*(d(:,1:nf-1) + d(:,2:nf));            % cell masses / spacing
cum  = [zeros(N,1), cumsum(mass,2)];            % distribution function at the fine nodes
target = u.*cum(:,nf);
cell_ = min(sum(cum(:,2:nf) < target,2) + 1,nf - 1);   % cell containing the quantile
lin  = (1:N)' + (cell_ - 1)*N;                   % linear index of (draw, cell)
f0 = d(lin); f1 = d(lin + N);                    % density at the two ends of the cell
qq = min(max((target - cum(lin))./mass(lin),0),1);     % share of the cell's mass
%density linear within the cell: f0*t + (f1-f0)*t^2/2 = qq*(f0+f1)/2, solved
%for t in the form that stays accurate when f1 is close to f0
den = f0 + sqrt(f0.^2 + qq.*(f1.^2 - f0.^2));
tt = qq;
pos_den = den > 0;
tt(pos_den) = qq(pos_den).*(f0(pos_den) + f1(pos_den))./den(pos_den);
pos = (cell_ - 1 + tt)/(nf - 1);
%max and min skip NaN, so a NaN among the inputs would otherwise come out as a
%finite but meaningless position
pos(~isfinite(target) | any(isnan(logf),2)) = NaN;
end
