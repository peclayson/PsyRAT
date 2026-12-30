# Gamma dynamic two-facet difference: derivation and target

This document specifies the location-scale Gamma extension of analyses 15 and 16.
The target is the six-block crossed random-effects structure of the Gaussian
dynamic two-facet difference model, with independent observation errors between
events. All model-implied observed-scale mean covariance components are retained.
It is a new, explicit target, identified by `gamma_difftrt_target`; it does not
change the covariance policies of older Gamma designs.

Two-occasion recovery evidence covers group G at three moderator values and the mean participant G in analysis 16. In the dedicated D study one fit missed the point-error tolerance and one was refused because of a software error, since corrected. In 400 simulated data sets with two occasions, group G for the average of both was within .10 of its planted value in 79% to 84%, and D over occasions was not recovered. [Recovery results and scope](gamma_dynamic_twofacet_validation.md)

The algebra below is a derivation from the stated probability model. Its checks
are in the test `TestGammaDynamicTwoFacetDerivation`. This test, and every other test and
test helper named below, is kept in the development repository and is not distributed with
the release. Passing those checks validates
the transformations and projection arithmetic, not the accuracy of posterior
estimation for every dataset. Live CmdStan recovery and calibration provide
separate evidence about estimation.

## 1. Probability model and index sharing

Let `e` denote event, `p` person, `o` occasion, and `t` the trial-level index. At a
fixed dimension value `z`, define

\[
\begin{aligned}
\log\mu_{epot}&=\alpha_e(z)+U_{P,e,p}+U_{O,e,o}+U_{T,e,t}
 +U_{PO,e,po}+U_{PT,e,pt}+U_{OT,e,ot},\\
\log\sigma_{ep}&=\ell_e(z)+W_{e,p},\\
Y_{epot}\mid\mu,\sigma&\sim
\operatorname{Gamma}\{(\mu_{epot}/\sigma_{ep})^2,
                       \mu_{epot}/\sigma_{ep}^2\}.
\end{aligned}
\]

The second Gamma parameter is the **rate**. Thus the conditional mean is `mu`
and conditional variance is `sigma^2`. In the scaled chi-square notation,
`nu = 2*(mu/sigma)^2`; no independent `nu` parameter is estimated.

Each grouping block is centered multivariate normal across events. Different
grouping blocks and different levels of a block are independent. The person
block jointly models the two location effects and two log-SD effects; arbitrary
valid location-scale correlations within that block are allowed. The other five
blocks contain the two event-specific location effects. The predictors enter
both `alpha_e(z)` and `ell_e(z)`, including `z1*z2` when two dimensions are used.
The random-effect covariance matrices do not depend on `z`.

When groups are supplied, each group is fitted independently. Participant
identity is the pair `(group, id)`, so groups may reuse local person labels.
Dimension standardization uses one value per such participant across the whole
sample, giving all groups the same predictor origin and scale. Occasion labels
are mapped to dense indices separately within each group; shared-occasion checks
and the `PO` and `OT` interactions use that same local mapping. This convention
does not model a participant or occasion effect shared between groups.

The two events can have distinct physical observations while sharing trial-level
random effects at the same trial **index**. The implementation assigns that index
from retained-row position within each person/occasion/event run; it is not an
externally supplied physical trial identifier. The ordering must therefore
support the intended ordinal alignment. That is the specified latent grouping
structure. Conditional independence of observations does not imply independence
of their conditional means. Independent, event-specific trial facets would be a
different model: it would set all cross-event log covariances involving `T` to
zero. Merely setting an observation copula correlation to zero would not do so.

For the D-study projection here, each event uses the first `n_e` levels of the
same ordered trial universe and the same complete set of `n_o` occasions.
Consequently the shared trial count is `m_t = min(n_1,n_2)`. This is a balanced
crossed **D-study projection**. For an exact finite-set interpretation the
counts must be integers. Participant summaries can supply fractional effective
trial counts (for example, medians over unequal occasion counts); extending
the same formulas to those values is an effective-count projection, not the
variance of their exact irregular observed mean. The provenance stamp states
`balanced_crossed_D_study_not_exact_irregular_observed_means`.

Unequal occasion sets/counts and arbitrary trial subsets require their actual
overlap to be specified and are outside this initial projection contract. An
integer count alone cannot establish overlap for arbitrary sets. Fit preflight
must verify shared occasion identities, not just equality of their counts.

## 2. Seven observed-scale mean components

Write

\[
\mathcal A=\{P,O,T,PO,PT,OT\},\quad
v_{A,e}=\operatorname{Var}(U_{A,e}),\quad
V_e=\sum_{A\in\mathcal A}v_{A,e},\quad
m_e(z)=\exp\{\alpha_e(z)+V_e/2\}.
\]

For one event, the covariance of two conditional means sharing precisely the
factor indices in `S` is

\[
F_e(S)=m_e(z)^2\operatorname{expm1}
       \left(\sum_{A\in\mathcal A:A\subseteq S}v_{A,e}\right),
\qquad F_e(\varnothing)=0.
\]

The component supported on `S` is

\[
K_{S,e}=\sum_{B\subseteq S}(-1)^{|S|-|B|}F_e(B).
\]

In explicit form, for distinct `x,y` in `{P,O,T}`,

\[
\begin{aligned}
K_{x,e}&=m_e^2(e^{v_{x,e}}-1),\\
K_{xy,e}&=m_e^2
 [e^{v_{x,e}+v_{y,e}+v_{xy,e}}-e^{v_{x,e}}-e^{v_{y,e}}+1],\\
R_e=K_{POT,e}&=m_e^2(e^{V_e}-1)
 -(K_{P,e}+K_{O,e}+K_{T,e}+K_{PO,e}+K_{PT,e}+K_{OT,e}).
\end{aligned}
\]

`R_e` is nonzero in general despite the absence of a log-scale three-way random
effect. Products of lower-order effects induce higher-order observed-scale
interactions. For example, with all log-scale two-way variances zero,
`R_e = m_e^2*expm1(v_P)*expm1(v_O)*expm1(v_T)`.

Subtraction is not the preferred numeric implementation near zero variances.
Put `D_A,e = exp(U_A,e - v_A,e/2)-1`. Independent centered factors imply that
products indexed by different subsets of `A` are orthogonal. Expanding
`mu_e = m_e*product_A(1+D_A,e)` assigns a product to the **union** of its factor
indices. Hence an alternative expression is

\[
K_{S,e}=m_e^2
 \sum_{\substack{\varnothing\ne J\subseteq\mathcal A\\\bigcup_{A\in J}A=S}}
 \prod_{A\in J}\operatorname{expm1}(v_{A,e}).
\]

All diagonal terms in this expression are nonnegative. The existing
`psyrat_gamma_mean_remainder_trt` evaluates the `S=POT` support-union sum.

## 3. Seven cross-event covariance components

Let `c_A = Cov(U_A,1,U_A,2) = rho_A*s_A,1*s_A,2`. For two event-specific means
with shared factor-index set `S`,

\[
F_{12}(S)=m_1m_2\operatorname{expm1}
         \left(\sum_{A\in\mathcal A:A\subseteq S}c_A\right),
\quad
C_S=\sum_{B\subseteq S}(-1)^{|S|-|B|}F_{12}(B).
\]

Equivalently,

\[
C_S=m_1m_2
 \sum_{\substack{\varnothing\ne J\subseteq\mathcal A\\\bigcup_{A\in J}A=S}}
 \prod_{A\in J}\operatorname{expm1}(c_A).
\]

The explicit main-effect, two-way, and three-way expressions are those in
section 2 with `m_e^2` replaced by `m_1*m_2` and `v_A,e` by `c_A`. Covariances
can be negative and must not be clipped to zero. Each component matrix
`[[K_S,1,C_S],[C_S,K_S,2]]` is positive semidefinite: it is a covariance matrix
of the centered expansion terms. Its difference-score variance is therefore

\[
K_{S,\Delta}=K_{S,1}+K_{S,2}-2C_S\geq0.
\]

With independent event-specific trial facets (`c_T=c_PT=c_OT=0`), support-union
enumeration gives `C_T=C_PT=C_OT=C_POT=0` exactly. With the shared blocks selected
for analyses 15/16, these generally survive. In particular `C_POT` survives
conditional observation independence and belongs in the pooled residual channel.
The static Gamma analysis-10 covariance selection and the older one-facet
residual approximation are not limiting identities required of this new target.

## 4. Observation variance and three different residual targets

Let `s_W,e^2 = Var(W_e,p)`. A centered observation error has zero conditional
mean. Therefore it is uncorrelated with the conditional mean, even when person
location and scale effects correlate. Independent observation draws also have
zero cross-event error covariance, even if their conditional variances correlate.

The group expected observation variance is

\[
Q_{e,\mathrm{pop}}(z)=E[\sigma_{ep}^2\mid z]
 =\exp\{2\ell_e(z)+2s_{W,e}^2\}.
\]

The participant and typical-person quantities are

\[
Q_{e,p}=\exp\{2[\ell_e(z_p)+w_{e,p}]\},\qquad
Q_{e,\mathrm{typ}}(z)=\exp\{2\ell_e(z)\}.
\]

The residual slot is `E_e = R_e + Q_e`; it contains the highest-order
mean-surface component and observation variance exactly once. The cross-event
residual slot is `C_E = C_POT`, with no observation covariance. Person-by-trial
and person-by-occasion remain separate components with their separate divisors.

The reference surfaces for both analyses 15 and 16 use `Q_pop` by default.
Their explicitly selected typical-person surfaces use `Q_typ`, while retaining
population mean components and `R_e`. Analysis 16 also reports each participant's
`Q_p` with the six population mean components plus population `R_e`, all evaluated
at that participant's `z`; changing the reference surface does not change these
participant quantities. Thus the subject target is
**population signal and population mean-surface interactions with the
participant's observation variance**. It is not the variance decomposition of
`Y` conditional on every realized person effect. Conditioning the entire model
on a person's effects, particularly correlated location-scale effects, would
define a different target.

Consequences checked explicitly: moving only a participant's location effect
does not change this location-scale subject target; moving their log-SD does;
setting their scale effect to zero agrees with the typical-person reference,
not the group marginal surface when `s_W,e > 0`. No `exp(2*V_e)` or within-person
facet factor multiplies a location-scale observation variance.

## 5. Exact projection for nested shared trials

For any factor-specific averages with `n_1,n_2` levels and `m` genuinely shared
levels, the cross-covariance multiplier is `m/(n_1*n_2)`. This follows directly
by summing the pairwise covariance of every cell in one average with every cell
in the other. Here define `h_t=min(n_1,n_2)/(n_1*n_2)=1/max(n_1,n_2)`.

For a component matrix with diagonal values `A_S,B_S` and covariance `C_S`,
the projected contrast components are

\[
\begin{aligned}
D_P&=A_P+B_P-2C_P,\\
D_O&=(A_O+B_O-2C_O)/n_o,\\
D_{PO}&=(A_{PO}+B_{PO}-2C_{PO})/n_o,\\
D_T&=A_T/n_1+B_T/n_2-2h_t C_T,\\
D_{PT}&=A_{PT}/n_1+B_{PT}/n_2-2h_t C_{PT},\\
D_{OT}&=A_{OT}/(n_1n_o)+B_{OT}/(n_2n_o)-2h_t C_{OT}/n_o,\\
D_E&=E_1/(n_1n_o)+E_2/(n_2n_o)-2h_t C_{POT}/n_o.
\end{aligned}
\]

For balanced integer counts, each is a variance of a specified contrast of
averages, hence nonnegative for valid component matrices. The algebra also
defines the disclosed effective-count projection for positive fractional trial
counts. The coefficient allocations are:

| Coefficient | Universe `U` | Relative error `A` | Additional absolute error `B` |
|---|---|---|---|
| Equivalence (CE) | `D_P+D_PO` | `D_PT+D_E` | `D_T+D_OT` |
| Stability (CS) | `D_P+D_PT` | `D_PO+D_E` | `D_O+D_OT` |
| Equivalence and stability (CES) | `D_P` | `D_PT+D_PO+D_E` | `D_T+D_O+D_OT` |

Then `G=U/(U+A)`, `D=U/(U+A+B)`, relative `SEM=sqrt(A)`, and absolute
`SEM=sqrt(A+B)`. The corresponding single-observation ICCs use `n_1=n_2=n_o=1`.
Posterior summaries must follow these draw-level transformations, rather than
forming a ratio from separately averaged components.

The harmonic convention used by older calculators has cross multiplier
`1/harmmean(n_1,n_2)=(n_1+n_2)/(2*n_1*n_2)`. This corresponds to shared count
`(n_1+n_2)/2`, which exceeds the smaller count when counts differ. It agrees
with the exact rule at equal fully shared counts and is not the rule for this
new path. The new calculators select `count_rule='nested_shared_trials'`;
existing callers retain their prior default behavior.

## 6. Verification and limits

The independent offline tests numerically integrate one- and two-dimensional
normal densities with Gauss-Hermite quadrature to obtain the means and centered
factor moments. They then enumerate products by support union. They do not call
the production converter to produce expected components. A separate direct
cell-pair covariance calculation verifies the unequal-count projection by
explicitly enumerating all observations in both averages; it does not use the
coefficient calculator or its count formula as its oracle.

Checks cover all seven diagonal/cross components, their sum and positive
semidefiniteness, mixed-sign cross-event correlations, dynamic mean and scale
slopes, the two-dimension interaction, group and typical-person surfaces,
participant residuals and ID ordering, CE/CS/CES, ICC, SEM, and the difference
between exact overlap and the older harmonic convention. Constant posterior
draws isolate arithmetic from posterior uncertainty in these tests.

The model must additionally pass live tests of generated Stan, full parameter
monitoring, latent-to-observed extraction for every component, known-truth
recovery, and repeated-simulation calibration. Few occasion levels can leave
the occasion variance and correlation weakly informed even with many people
and trials. Successful compilation, a plausible coefficient, or convergence of
one fit cannot establish high-confidence recovery of all components.

Global moderator standardization and matched event occasion sets also do not
establish design identification within independently fitted groups. Collinear
moderator or interaction columns cannot identify their separate fixed effects.
If a fitted group has only one occasion, the person and person-by-occasion
incidence kernels coincide, as do the trial and trial-by-occasion kernels.
Other incomplete crossing patterns can cause analogous aliases. The likelihood
then depends on sums of aliased covariance matrices and cannot identify their
separate components. Proper priors can produce a posterior without restoring
that missing information. The new preflight therefore checks each group's
occasion replication and fixed-design rank, both before and after the existing
input serialization. It also checks linear independence of the six latent
mean covariance kernels in each event margin and the cross-event block.

Each kernel entry depends only on which of P/O/T the observations share.
There are seven nonzero sharing patterns. Their six-column rows have exactly
one linear relation, with every coefficient nonzero, so any six rows are
independent. Contingency coincidence counts and inclusion-exclusion determine
which patterns occur without constructing an observation-by-observation matrix.
Fixed-design numerical rank uses unit-column scaling and the standard SVD
tolerance `max(size(D))*eps(largest_singular_value)`; there is no arbitrary
correlation cutoff. All groups are checked before any group is fitted.
These are necessary structural checks. Passing them does not establish
adequate information or practical estimation precision.

## 7. Existence of posterior moments and the new SD prior

The observed-scale components contain `exp(S^2)` or `exp(2*S^2)`, where `S`
is a random-effect SD on a log scale. A proper posterior for `S` does not by
itself imply finite posterior moments of these transformations. In particular,
the unmodified half-Student-t priors inherited by the static Gamma builder are
not suitable for a claim that their transformed posterior means are finite.

Gardini, Trivisano, and Fabrizi (2021) identify the analogous problem for mixed
models fitted to log-transformed outcomes and discuss restrictions on prior
tails. Their theorem does not cover this Gamma likelihood with estimated LKJ
correlations. The lower and upper bounds below give a separate argument for
the present model. See [their primary article, section 3](https://link.springer.com/article/10.1007/s11336-021-09769-y).

### Why additional data cannot repair a polynomial SD tail

Choose any one log-SD `S` and let `K` be the finite number of levels in its
grouping block. Work in centered realized effects `r`, which is the same model
as the noncentered reference parameterization after a change of variables. Restrict
all realized effects, fixed coefficients, and other SDs to compact boxes of
positive prior probability, and restrict correlation matrices to a compact
neighborhood of the identity. The Gamma likelihood is continuous and strictly
positive for positive finite data on that region, so it has a positive lower
bound that does not depend on `S`.

For large `S`, the joint normal density of the `K` realized effects in the
chosen dimension is bounded below by a positive constant times `S^(-K)` on
this region. The other dimensions of each correlated normal block contribute
bounded factors: its determinant supplies the `S^(-K)` factor and its
quadratic form remains bounded. A half-t with three degrees of freedom has a
tail proportional to `S^(-4)`. Consequently the marginal posterior for `S`
has at least polynomial mass in this region. For any `a>0`, the numerator of
the posterior expectation of a positive target bounded below by `exp(a*S^2)`
there is bounded below by

\[
 C\int_M^\infty e^{aS^2}S^{-(K+4)}\,dS=\infty.
\]

For example, the group observation variance includes
`exp(2*ell_e(z)+2*S_scale,e^2)`, and each observed mean component has a
positive exponentially growing direction of this kind. Assuming the posterior
normalizing constant is finite, these nonnegative targets have infinite
posterior means under the unmodified half-t tails. More finite grouping levels
increase the polynomial exponent but do not change this conclusion. Rank-based
convergence diagnostics or a stable finite-chain sample mean do not establish
existence of the population posterior mean. This issue concerns moments of
transformed parameters; it does not imply that every posterior quantile or
bounded reliability coefficient is undefined.

### Prior used only by the new analyses 15/16

For **each of the fourteen log-scale SDs** (two locations in each of six blocks,
plus two person log-SD effects), retain the existing half-t core scale `a_j` and
use the proper density

\[
p(S_j\mid a_j,c)\ \propto\
 t_3^+(S_j;0,a_j)\exp\{-(S_j/c)^4\},\qquad S_j\ge0.
\]

The fixed, finite, positive tail scale is
`priors.gamma.dynamic_trt_tail_scale`, with a predeclared default of `1`.
It is not a sampled hyperparameter. All fixed location/scale coefficients keep
their proper normal priors, and the proper LKJ priors are unchanged. The
regularizer belongs to the new dynamic two-facet builder only: older Gamma
models retain their existing priors and require a separate scientific audit.
The fixed-hyperparameter normalization constants can be omitted for posterior
sampling within a specified model. Comparing marginal likelihoods or Bayes
factors across different tail scales would require those constants; raw
`lp__` values do not supply that comparison.

**Occasion SDs since the owner ruling of 2026-11-16.** For the two occasion SDs
the core is half-normal with scale `s = priors.gamma.dynamic_trt_occ_sd_scale`
(default 0.15) in place of the half-t core:

\[
p(S_j\mid s,c)\ \propto\ \exp\{-S_j^2/(2s^2)\}\exp\{-(S_j/c)^4\},\qquad S_j\ge0 .
\]

The finite-moment argument above uses only the quartic factor and a bounded
core, so it holds unchanged for this core. The reason for the change is not
moments: with two occasions the occasion variance is identified by one degree
of freedom, the posterior of the occasion SD stays close to its prior, and the
half-t core with scale 0.35 put substantial prior mass on session-wide shifts
in the mean that are implausibly large (a ratio of two session means above 4.2
with prior probability .025). The other twelve SDs keep the display above.

This is a change in the statistical prior, not a computational device or a
claim of prior neutrality. It leaves support unbounded and smoothly suppresses
the remote tail without imposing a hard maximum SD. Sensitivity scales `0.75`
and `1.5` are specified prospectively; sampling and prior-predictive checks must
use each specified prior rather than selecting a tail scale that improves
recovery on the same simulated data. On a log scale, `exp(S)` gives the
one-SD multiplicative factor for a location effect. Prior predictive assessment
must also examine all components jointly, because `V_e` sums six variances and
the person scale distribution contributes separately.

### A Gamma likelihood envelope proves finite moments

For an observation `y>0`, put `a=(mu/sigma)^2` and `t=y/mu`. Its density is

\[
 f(y\mid\mu,\sigma)
  =\frac{(at)^a e^{-at}}{y\,\Gamma(a)}
  \le\frac{a^a e^{-a}}{y\,\Gamma(a)}
  \le\frac{\sqrt a}{\sqrt{2\pi}\,y}
  =\frac{\mu}{\sqrt{2\pi}\,y\sigma}.
\]

The first inequality maximizes `x^a*exp(-x)` at `x=a`; the second uses the
Stirling lower bound `Gamma(a) >= sqrt(2*pi)*a^(a-1/2)*exp(-a)` for `a>0`.
Thus a finite dataset's likelihood is bounded above by a constant times an
exponential of a **linear** combination of fixed coefficients and realized
normal effects. Integrating the proper normal fixed-effect priors is finite.
For a centered multivariate normal block, integrating an exponential-linear
term gives `exp(l'*Sigma*l/2)`. Since correlations have magnitude at most one,
this is bounded by `exp(C*sum_j S_j^2)` for a finite data-dependent `C`, uniformly
over the LKJ correlation matrices, including near their singular boundary.

Every positive finite-order moment of an observed component is bounded by
another exponential-quadratic function of the log-SDs and an exponential-linear
function of the fixed coefficients. For example, `0 <= K_S,e <= Var(mu_e) <=
exp(2*alpha_e+2*V_e)` and `|C_S| <= sqrt(K_S,1*K_S,2)`. Participant observation
variance also has this form after its realized normal effects are integrated.
The remaining SD integrals are therefore bounded by products of integrals of
the form

\[
 \int_0^\infty t_3^+(S;0,a)
       \exp\{C'S^2-(S/c)^4\}\,dS<\infty
\]

for every finite `C'`. The quartic term dominates the quadratic term for any
fixed finite positive `c`. This proves posterior propriety and all positive
finite-order moments of the stated nonnegative components, their contrasts,
SDs and SEMs, and absolute moments of cross-covariances, for the specified
proper normal fixed-effect and proper LKJ priors and positive finite data.
The bounded reliability coefficients have finite moments as well. The proof
does not assert that a finite MCMC run estimates those moments precisely.

A half-normal log-SD prior with scale below `0.5` would make the **prior first
moment** of `exp(2*S^2)` finite; its prior second moment needs a scale below
`1/sqrt(8)`. Those thresholds alone are not a sufficient uniform posterior
argument because the likelihood envelope adds a quadratic term depending on
the finite design. The quartic regularizer avoids choosing a tail rate based
on the desired moment order or sample size.

### Independent sampling and checks

An exact independent sampler proposes `S` from its half-t core and accepts
with probability `exp(-(S/c)^4)`. (The helper named below implements the half-t
core only; a half-normal core for the two occasion SDs is added to it before any
calibration run that draws from the prior.) Its acceptance probability is the unknown
normalizing constant relative to that core, so no normalizer is needed to
sample. The test helper `PsyRATGammaQuarticPriorReference` implements this using
the normal/chi-square construction of a Student-t variate and supplies adaptive
quadrature of its density and exponential-square moments. The helper is for
validation, not production fitting. It can supply independent prior draws for
simulation-based calibration.

`TestGammaDynamicTwoFacetPrior` checks density normalization, first and second
moments of the transformed variance factor at the predeclared tail scales,
rejection-sampler acceptance and distribution against quadrature, the Gamma
likelihood envelope, and confinement of the regularizer to the new builder.
The finite-moment result is analytical; numerical quadrature corroborates
specified cases and does not replace the proof. Large but finite second
moments can still demand long runs, particularly at a weaker tail scale.


## Coordinates of the sampler

Sections 1 to 5 and the priors above define the model and its target. This section describes how
its posterior is sampled, which changes neither. Since 2026-12-25 analyses 15 and 16 use the
coordinates of analyses 10 and 18. `psyrat_gamma_trt_cellcoord` writes them. The later sections on
coordinates derive those of the earlier programs. They stay here because the recorded fits of
analyses 15 and 16 were made with them.

**Decomposition.** Let there be `T` trial levels and `O` occasions, and give every cell of the two
occasion interactions an effect, as under "Full grids" below. With a bar for the mean over trial
levels and `x_p` for the moderators of participant `p`, the log mean of a score is

\[
 \log\mu_{epot}=c_{epo}+d_{eot}+U_{PT,e,pt},\qquad
 c_{epo}=\pi_{eo}+x_p^\mathsf{T}\beta_e+U_{P,e,p}+U_{PO,e,po},
\]
\[
 \pi_{eo}=\alpha_e(0)+\bar U_{T,e}+U_{O,e,o}+\bar U_{OT,e,o},\qquad
 d_{eot}=(U_{T,e,t}-\bar U_{T,e})+(U_{OT,e,ot}-\bar U_{OT,e,o}).
\]

The program samples `d`, then the population values `pi` with the slopes `beta`, then the cells `c` of
every participant, then the log residual SDs, then `U_PT`. Under the prior the trial part `d`, the
population values, the deviations of the cells from them and `U_PT` are independent of each other.
Take an orthonormal basis of the occasions whose first vector is constant. In it `pi` has the
covariance `O (S_b + Sigma_T/T + Sigma_O/O + Sigma_TO/(O T))` in the first component and
`Sigma_O + Sigma_TO/T` in every other one, with `S_b` the diagonal prior covariance of the intercepts.
The deviations of a participant have `O Sigma_P + Sigma_PO` in the first component and `Sigma_PO` in
every other one. `Sigma_P` is the block of the two log means. The trial part `d` is sampled in two
independent parts: its mean over the occasions, whose contrasts between trial levels have the
covariance `Sigma_T + Sigma_TO/O`, and the rest, with `Sigma_TO`.

**The map of a block.** Let the block have the prior `N(a, F F')` given the blocks before it, and let
`v'q - q'C q/2` approximate the log likelihood as a function of its deviation `q = F z` from `a`. With
the lower Cholesky factor `R` of `I + F'C F = R R'` the program samples `w` and sets

\[
 z=R^{-\mathsf{T}}\,(w+R^{-1}F^\mathsf{T}v).
\]

(The function `level_effects` in the program calls this factor `T` and receives `-v`, so its comment
shows a minus sign.)

The log prior density of the block and the log Jacobian of the map then add up to
`-z'z/2 - sum(log(diag(R)))` and a constant. No block is divided by an SD, so an SD near zero costs no
precision. `C` and `v` come from centers that are computed from the scores before sampling. A score `y`
with center `m` counts as a Gaussian observation `y/m - 1` of the deviation of its log mean, limited
to 5 residual SDs. Its precision is `(m/sigma)^2`, averaged over the scores of that participant and
event. For the population values the cells and `U_PT` are integrated out of this approximation, and for
the cells `U_PT`. The log residual SDs are sampled in the same way, in two blocks: their intercepts and
slopes with the participants integrated out, then the participants. The scores give an estimate of a
participant's log coefficient of variation. The participant's current mean log mean is added to it. The
log residual SDs therefore follow the cells for two reasons: that mean, and the correlation with the
person effects of the log means in the person block. The trial part `d` keeps the symmetric partial
noncentering derived below, with an information `C` of 11 per score, but its center moves: with the
prior covariance `S` of a block and its estimate `h` from the scores, `(S^{-1}+C)^{-1/2} C h` is added to
the sampled coordinates. At zero they then give `(S^{-1}+C)^{-1} C h`, the estimate drawn toward zero.

A map depends on the covariance parameters, on earlier blocks and on constants only. The Jacobian of
all maps together is therefore block triangular and exact. The approximation decides how fast the
sampler moves and not where: the posterior does not depend on it.

**Where a chain starts.** The sampled coordinates start near zero, so every effect starts near its
estimate from the scores. Each SD is a fixed start scale times a positive parameter that starts near
one. For persons, trials, cells, trials by occasion and persons by trial the scale is the size of these
effects in the scores: their root mean square in the fit that also gives the centers (`effect_mode`),
with two made-up levels of SD .35 added so that it is never zero. The occasion SDs start at the scale of
their prior, the SDs of the persons' log residual SDs at .1.

The start matters for two reasons. (1) The posterior can have a second maximum, in which a chain stays.
With the residual SD constant within a participant, the gamma density of a trial whose scores all lie
far above the others rises again where the mean is more than about 3.5 to 5.6 times too low (residual
SDs of .1 to 1 times the mean). All chains of a fit can agree on such a solution, and then no comparison
of the chains shows it. (2) From SDs far below the noise, a chain first counts the person-by-trial
differences of scores with little noise as noise, and it can need hundreds of iterations or more to find
these effects. In 41 simulated data sets with effects drawn from the priors (24 participants, 50 trials,
two occasions, four chains of 400 iterations each) none of 164 chains had either fault at the end. From
SDs at a tenth of the noise and trial effects at zero, 98 of 164 had one of them.

**Quantities drawn afterwards.** The sampled values fix three sums: the mean of `pi` over the
occasions, its contrasts between occasions, and the mean of the cells of every participant. The
intercepts, the occasion effects (`r_occ`) and the person effects of the log means (the first two
columns of `r_id`) are drawn from their Gaussian conditional distributions given these sums; the person
effects are drawn given the participant's deviations of the two log residual SDs as well. Each is a
draw of the parts from their prior plus the regression on the gap between the sampled sum and the
drawn one. The slopes, the intercepts of the log residual SDs and the other two columns of `r_id` are
functions of the sampled values. A fresh draw cannot show whether the chains mixed, so the convergence
check also reads the sampled coordinates and the means of `pi`.

**Checks.** Development tests compare the compiled program with a dense form of the model. The [recovery record](gamma_dynamic_twofacet_validation.md) compares its
fits with those of the earlier program.

## Grand-mean collapse and its validation limits

*Coordinates of an earlier program. For the present ones see [Coordinates of the sampler](#coordinates-of-the-sampler).*

The initial implementation used centered realized effects, with the four person
location/scale totals sampled together. Density and all-coordinate gradient
checks verified that representation against the noncentered model. Its full
fits nevertheless failed the sampling criteria. The intermediate representation
integrates out the Gaussian block grand means exactly; it preserves the
likelihood, priors and observed-scale target. Its completed full fits also fail
the fixed sampling criteria. The final section derives the subsequent extension
to all person-level moderator directions.

For block A, write its N_A by d_A matrix of realized effects as

\[
 R_A=\mathbf1 g_A^\top+Q_A H_A,\qquad
 Q_A^\top Q_A=I,\quad Q_A^\top\mathbf1=0.
\]

Conditional on the original covariance matrix Sigma_A, the rows of H_A are
independent N(0,Sigma_A), and g_A is independently N(0,Sigma_A/N_A). The matrix
Q_A is an isometry onto the zero-sum subspace. There is no variance inflation
by N_A/(N_A-1): the retained distribution of the grand mean restores the
original marginal variance. N_A counts all modeled levels, including levels
not observed in one event. These are computational coordinates, not a new
zero-sum assumption about the original random effects.

Let b contain the two original log-mean and two log-SD intercepts, with their
unchanged prior N(m,D). Stack all 14 block grand-mean coordinates in g, with
covariance C=blockdiag(Sigma_A/N_A). Let M=[I4,E,E,E,E,E], where E maps a
paired mean effect into the first two of four coordinates. Conditional on the
retained moderator slopes B, let c(B) be their average predictor across people.
Then

\[
 G=b+Mg+c(B),\qquad V=D+MCM^\top,\qquad
 G\mid B,\{\Sigma_A\}\sim N(m+c(B),V).
\]

The Gamma likelihood depends on the removed coordinates only through G.
Its predictors use G, the zero-sum deviations and separately centered supplied
moderator columns. The interaction column z1*z2 is centered directly; it is
not replaced by a product of centered main effects. Thus the identity also
holds for nonzero within-group moderator means and unequal observed trial
counts. The representative person/event row is used only after verifying
that its predictor values are constant across that person's observations.

Original intercepts and realized effects are recovered jointly. With
`delta=G-m-c(B)`, draw independent g0~N(0,C) and b0~N(0,D), and set

\[
 g=g_0+CM^\top V^{-1}(\delta-Mg_0-b_0),\qquad
 b=G-c(B)-Mg,\qquad R_A=\mathbf1 g_A^\top+Q_AH_A.
\]

Linear solves implement these expressions. This is the exact joint conditional
Gaussian law; drawing each grand mean independently would be incorrect.
The original b/r/theta names and the original covariance hyperparameters are
retained for extraction. Using G as the original intercept or treating H as
unconstrained original effects would change the variance-component estimand.

The conditional intercept mean is m+D V^-1 delta. Its covariance is
D-D V^-1 D, but that subtraction can erase small positive variances. With
K=MCM', C=L_C L_C' and D=L_D L_D', the implementation uses the equivalent
sum of Gram matrices

\[
 J_1=DV^{-1}ML_C,\qquad J_2=KV^{-1}L_D,\qquad
 \operatorname{Cov}(b\mid G,B,\Sigma)=J_1J_1^\top+J_2J_2^\top.
\]

Known block Cholesky factors construct L_C directly, avoiding another
factorization of a nearly singular covariance. These changes stabilize the
generated quantities and leave the model density unchanged. Numerical checks
include tiny SDs and correlations near both boundaries; finite precision can
still limit resolution of very small eigenvalues.

The map (b,g) to (G,g) has unit Jacobian. For each block,
`dR_A=N_A^(d_A/2) dg_A dH_A`. Normalized density comparisons account for this
fixed factor and augment the collapsed density with the conditional law of g.
No additional parameter-dependent prior is introduced. Compiled comparisons
cover one- and two-moderator designs and the full subject-design input. The
vectorized Gamma kernel equals the original scaled chi-square likelihood,
including its parameter-dependent normalizers. Compiler settings and numerical
tolerances are recorded in the validation evidence.

Conditional reconstruction adds fresh random variation to recovered outputs.
Diagnostics therefore include the sampled G/H/slopes/SD/correlation coordinates,
conditional intercept means and covariances, and exact conditional expected
observed-scale moments. The latter follow Gaussian moment-generating functions;
ratios of conditional expected components are not substituted for draw-level
reliability coefficients or posterior quantiles. Original output quantities
are monitored separately. Marginalization removes 14 sampled coordinates;
interaction row/column means and moderator directions can still cause slow
mixing. Mathematical equivalence and improved pilot performance do not replace
the unchanged full-run convergence and Monte Carlo precision criteria.

## Stable evaluation of nearly coincident event contrasts

Computing event components accurately is insufficient when their difference is
much smaller than either event variance. An independent edge audit found that
forming `R+Q` and then subtracting twice the cross-event covariance could erase
the independent observation variance. A log-SD transfer through the older
coefficient kernel could introduce an additional rounding residual. The problem
also occurs inside the correlation support, at `rho = 1-eps`, rather than only
at the singular endpoint. The new 15/16 paths therefore evaluate contrasts
directly and keep observation noise separate through the subtraction.

For a nonempty subset `J` of the six independent Gaussian blocks, let

\[
 A_J=m_1^2\prod_{j\in J}\operatorname{expm1}(s_{1j}^2),\quad
 B_J=m_2^2\prod_{j\in J}\operatorname{expm1}(s_{2j}^2),\quad
 C_J=m_1m_2\prod_{j\in J}\operatorname{expm1}(\rho_js_{1j}s_{2j}).
\]

The covariance bound gives `|C_J| <= sqrt(A_J B_J)`. Consequently

\[
 A_J+B_J-2C_J=(\sqrt{A_J}-\sqrt{B_J})^2+
 2\sqrt{A_JB_J}\{1-\operatorname{sign}(C_J)e^{-H_J}\},\quad
 H_J=-\log\frac{|C_J|}{\sqrt{A_JB_J}}\ge0.
\]

Both terms are nonnegative. Their log ratios and small deficits are evaluated
with `log1p` and `expm1`; the covariance sign is retained. Summing these terms
by support union gives the same seven mean contrast components derived above.
Zero SDs and zero correlations use their direct limits, without singular logs.

For one factor, put `a=s_1`, `b=s_2`, `g=ab`, and `r=abs(rho)`. Its contribution
to `H_J` is

\[
 h(a,b)+\log\operatorname{expm1}(g)
       -\log\operatorname{expm1}(rg)
       +\mathbf1_{\rho<0}\,rg,
\quad
 h(a,b)=\tfrac12\log[\operatorname{expm1}(a^2)
                            \operatorname{expm1}(b^2)]
                    -\log\operatorname{expm1}(ab).
\]

For `max(a,b)<=1`, the implementation factors the Bernoulli expansion:

\[
 h(a,b)=(a-b)^2\left[\frac14+
 \sum_{k=1}^{12}\frac{B_{2k}}{4k(2k)!}
 \left(\sum_{j=0}^{2k-1}a^{2k-1-j}b^j\right)^2\right]
 +\text{remainder}.
\]

The relative truncation bound is below `3.11e-19` throughout that domain;
roundoff is a separate error source. The bound follows from
`|B_(2k)|/(2k)! = 2*zeta(2k)/(2*pi)^(2k)` and `h >= (a-b)^2/4`.
The Bernoulli generating function and zeta identity follow
[NIST DLMF 24.2.1](https://dlmf.nist.gov/24.2.E1) and
[NIST DLMF 25.6.2](https://dlmf.nist.gov/25.6.E2). The symmetric-difference
expansion and truncation bound above are derived here from those identities.
For larger SDs, the same quantity is a positive integral of the curvature of
`F(x)=log(expm1(exp(x)))`. With `d=abs(log(a/b))`,

\[
 h(a,b)=\frac{d^2}{2}\int_0^1(1-u)
  [F''(\log g+du)+F''(\log g-du)]\,du,
\qquad
 F''(\log v)=\frac{v[1-(1+v)e^{-v}]}{(1-e^{-v})^2}.
\]

`quadgk` evaluates this positive integral with an explicitly checked relative
error estimate of `5e-13`; failure raises an error. The estimate is a numerical
diagnostic, not an interval-arithmetic proof. A bounded small-`v` expansion
avoids cancellation in the curvature itself.

Nested trial projection also has a nonnegative form. For `n1<=n2`,

\[
 \frac{A_S}{n_1}+\frac{B_S}{n_2}-\frac{2C_S}{n_2}
 =\frac{K_{S,\Delta}}{n_2}
  +A_S\frac{n_2-n_1}{n_1n_2}.
\]

Occasion-indexed components are additionally divided by the common occasion
count. Only then is independent observation noise added to the residual:
`Q1/(n1*nocc)+Q2/(n2*nocc)`. The raw residual contrast adds `Q1+Q2` to the raw
mean remainder contrast. Group coefficients, participant SEMs, raw ICCs and
variance-table contrast rows use these same stable quantities. Existing design
kernels retain their established calculations.

These identities preserve the model, priors, targets and sampling protocol.
They improve arithmetic for representable results; they do not confer unlimited
precision, prevent every underflow/overflow, or establish MCMC convergence.


## Exact integration of person moderator directions

*Coordinates of an earlier program. For the present ones see [Coordinates of the sampler](#coordinates-of-the-sampler).*

The next computational representation extends the grand-mean collapse to all
person-effect directions aligned with the fixed moderator design. Its scratch
normalized-density, gradient and joint-reconstruction proofs have passed on the
recorded inputs. Production integration and affected regression checks are
complete. The specified one- and two-moderator full simulation checks now pass
their fixed sampling screens; broader calibration and release requirements
remain open. Mathematical equivalence alone is not evidence of good mixing.

Let `P` be the person count, `q=2` or `4`, and let `X` be the common person-level
design `[1,z1]` or `[1,z1,z2,z1*z2]`, using the actual serialized columns. The
interaction is used as supplied. The events must have identical active person
predictors and zero inactive event columns. Let `B` be the `q` by `4` coefficient
matrix, with columns `[mean1,mean2,logSD1,logSD2]`; its rows follow the design
columns. In column-major order, `vec(B) ~ Normal(m,D)` retains all original
proper independent normal priors, including their already-emitted numerical
constants. The extracted slope vectors are restored in event-interleaved order.

Use `X=U R`, with `U'U=I`, and an orthogonal complement `Q0`. Decompose the
original person effects as

\[
 r_{id}=U t+Q_0 H,\qquad
 t_j,H_k\mid\Sigma_{id}\stackrel{ind}{\sim}N_4(0,\Sigma_{id}).
\]

There are `q` rows in `t` and `P-q` in `H`; `P=q` is legal. The person block
retains all six mean/scale correlations. This is an orthogonal change of
coordinates with no variance inflation or constraint on the original effects.
The data-only QR uses column scaling to avoid squared-norm underflow, then
restores `R` to the original predictor units. Rank is checked after column
normalization. Neither an inverse Gram matrix nor an inverse `R` is required.

The five other blocks retain their grand-mean/deviation decompositions above.
Stack their ten grand-mean entries in `g`, with covariance `Cg`. Let
`E=[I2,I2,I2,I2,I2;zeros(2,10)]`, so `h=E*g` has two mean entries and zero scale
entries. The likelihood depends on the removed coefficients and random
projections only through

\[
 F=RB+t+(Re_1)h^\top,\qquad
 UF+Q_0H=XB+r_{id}+\mathbf1h^\top.
\]

Write `d=4q`, `A=I4` Kronecker `R`, `v=[vec(t);g]`, and
`C=blockdiag(Sigma_id` Kronecker `I_q,Cg)`. With
`M=[I_d,E` Kronecker `(R*e1)]`, the exact marginal law is

\[
 f=\operatorname{vec}(F)=A\operatorname{vec}(B)+Mv,
 \qquad f\mid\Sigma\sim N_d(Am,ADA^\top+MCM^\top).
\]

**Coordinates since the owner ruling of 2026-11-16.** The intercept entries of
`m` are data (`mu_prior_center`, `log_sigma_prior_center`; see
[priors and sensitivity](priors_and_sensitivity.md)), and the program samples
`f - Am` in place of `f`. The person totals are computed as `U(F+F_c)+Q0 H`,
where the fixed matrix `F_c` holds `Am`; the prior on the sampled coordinates
has mean zero and the covariance above; and `delta` in the reconstruction below
is the sampled coordinate itself. A shift by a constant has unit Jacobian, so
the posterior is unchanged. The shift sets the starting point: random initial
values within a small radius place every chain at the data-derived centers,
whatever the measurement units.

The original coefficient prior remains in original predictor units; independent
priors are not substituted on the transformed totals. The reduction relative
to the original parameterization is `4q+10` sampled coordinates, only four or
twelve more than the grand-only version. This removes the fixed scale-slope
versus person-projection dependence exactly. Person-by-trial/occasion aliases,
nonlinear curvature and weak information remain possible.

### Joint reconstruction without covariance subtraction

Use the known factors `D=LD*LD'`, `C=LC*LC'`, with the person factor
`diag(sd_id)*L_id` Kronecker `I_q`. Form `W=[A*LD,M*LC]`. The full QR of `W'`
gives `[Q1,Q2]*[T;0]`, where `T` is square upper triangular. Thus the marginal
Cholesky factor is `T'`. For `delta=f-Am`, draw

\[
 z_{mean}=Q_1(T^\top)^{-1}\delta,\qquad
 z=z_{mean}+Q_2\eta,\qquad \eta\sim N_{d+10}(0,I),
\]

and reconstruct jointly

\[
 \operatorname{vec}(B)=m+L_Dz_{1:d},\qquad
 v=L_Cz_{(d+1):(2d+10)}.
\]

The proof is the orthogonal decomposition of independent standard normal
prior coordinates: `Q1'z=solve(T',delta)`, while `Q2'z` remains an independent
standard normal. This preserves every coefficient/person/other-grand
correlation. Recover `r_id=U*t+Q0*H`, the other original block effects, and
`theta_id=X*B+r_id` before extraction.

The full conditional coefficient mean is `m+LD*z_mean[1:d]`. Its covariance
has factor `JB=LD*Q2[1:d,:]`, so it is evaluated as `JB*JB'`, without subtraction
of nearly equal covariance matrices. Stan's positive-diagonal QR convention
and lack of pivoting are documented in the
[Stan 2.38 matrix reference](https://mc-stan.org/docs/2_38/functions-reference/matrix_operations.html#qr-decomposition).
The small joint QR has at most 42 rows and 16 columns; the person QR is data-only.

For an augmented-density proof, reintroduce original `B` and `g` and set
`t=F-RB-(R*e1)*h'`. This substitution has unit Jacobian, as does the person
rotation. Only the five other grand-mean maps contribute `sum_A log(N_A)`.
The normalized conditional density of `(B,g)|F` must be restored before comparing
with the original joint density. The recorded proof derives its constants and
Jacobians analytically; no constant is fitted to observed density differences.

### Conditional targets, exact zeros, and finite precision

At any original-design row `x`, use the full `4q` conditional coefficient moments:
`m_e(x)=x*mB_e` and `C_ef(x)=x*CovB_ef*x'`. Then

\[
 E(e^{2xB_e}\mid f,\Sigma)=e^{2m_e(x)+2C_{ee}(x)},\qquad
 E(e^{xB_1+xB_2}\mid f,\Sigma)
 =e^{m_1(x)+m_2(x)+[C_{11}(x)+C_{22}(x)+2C_{12}(x)]/2}.
\]

These factors give conditional expected components; they do not turn a ratio
of conditional component means into an expected reliability coefficient. The
population observation variance additionally includes its existing
`exp(2*sd_id_scale^2)` factor.

The full own-person scale predictor is deterministic conditional on the sampled
state at the serialized row `x_p`: `x_p*B_scale+r_id_scale` equals the appropriate
entry of `U*F+Q0*H`. Public subject summaries use stored pre-RDump predictor
values `x_s`. Their predictor is therefore the deterministic modeled predictor
plus `(x_s-x_p)*B_scale`, with the corresponding conditional mean and generally
nonzero covariance. The public target must not silently be changed to `x_p`.

All sampled coordinates, full conditional coefficient moments, conditional
observed moments and original extracted quantities require diagnostics.
A conditional covariance may be structurally zero when the exact serialized
Gram matrix separates the design columns into orthogonal blocks. Eligibility
requires a source-and-data proof, never a small observed value or empirical
constancy. Two columns are separated by exact cancellation of sign-paired
identical factor tuples, or by a cross-product of at most `1e-12` times the
product of their lengths. The second rule covers a centered moderator whose
serialized values sum to zero without mirror-image pairs, and the residue near
`1e-17` that standardization can leave at the sample mean. With one moderator,
a cross-product ratio `g` bounds each cross-block conditional covariance by
`g/sqrt(1-g^2)` times the product of the two conditional SDs. Unproved
pairs remain connected. Cross-block coefficient covariances then vanish because
the original coefficient prior is diagonal and the person projection covariance
is `Sigma_id` Kronecker `I_q`. The other grand means affect only the block
containing the intercept. A separate arithmetic bound checks the computed zero;
a failed bound is unassessed, not exempted. Raw numerical values are preserved.

Finite precision remains a material limit. The recorded checks pass on both
actual designs and the saturated design, including very small SDs and tiny
predictor-column scales. Deliberately nearly collinear, full-rank inputs with
condition number about `2e10` fail five of six original covariance checks;
those failures and thresholds are retained. A large reconstruction residual
can expose trouble, but a small residual cannot by itself certify accurate
forward covariances. The proof is mathematical; numerical accuracy and sampling
acceptance remain bounded empirical claims reported in the validation record.

## Symmetric partial noncentering of the five facet deviations

*The present program uses this map for the trial effects and the trial-by-occasion effects only. See
[Coordinates of the sampler](#coordinates-of-the-sampler).*

The two-occasion qualification candidate changes only the coordinates of the
trial, occasion, person-by-trial, person-by-occasion and trial-by-occasion
deviations. The person-design collapse and all original priors and estimands
remain unchanged. This construction has an independent algebraic review;
the candidate's numerical and sampling qualification is recorded separately.

For a facet with covariance `Sigma = D L L' D`, let `B` be the existing
`N` by `N-1` zero-sum isometry, and `n_e` the actual observation counts for
each level in event `e`. For row `i`, fix

\[
 C_i=\operatorname{diag}(c_{i1},c_{i2}),\qquad
 c_{ie}=11\,[B^\mathsf{T}\operatorname{diag}(n_e)B]_{ii}.
\]

These constants use actual design counts, not planted or sampled parameters.
With `a=1/(N+sqrt(N))`, the diagonal is

\[
 (1-a)^2 n_{ie}+a^2\sum_{k<N,\,k\ne i}n_{ke}+n_{Ne}/N.
\]

The sum excludes the final level. Equal counts reduce to the common count;
for two levels the sole row receives `(n_1e+n_2e)/2`. Unequal counts also
produce off-diagonal information; using only the diagonal is a coordinate
choice, not a claim that likelihood rows or facets are independent.

Set `A_i=(Sigma^{-1}+C_i)^{-1}`, let `S_i` be its symmetric positive-definite
square root, sample row `w_i`, and set `H_i=w_i S_i`. This is bijective for
positive-definite `Sigma` and finite nonnegative constants. Writing

\[
 K_i=\det(I+\Sigma C_i)
 =1+c_{i1}\Sigma_{11}+c_{i2}\Sigma_{22}
   +c_{i1}c_{i2}\det\Sigma,
\]

gives `log det S_i = log sd_1 + log sd_2 + log L_22 - log(K_i)/2`.
Adding this Jacobian to the original bivariate-normal density cancels its
scale/correlation normalizer. For column `z_i=(D L)^{-1} H_i'`, the resulting
row log density is exactly

\[
 -\tfrac12 z_i^\mathsf{T}z_i-\tfrac12\log K_i-\log(2\pi).
\]

The net `-log(K_i)/2` term alone is not the full Jacobian for comparing
centered and transformed log densities. The covariance parameters are
retained coordinates, so the full joint Jacobian is block triangular and
has the product of these row determinants. At `C_i=0`, `w_i` has a standard
normal prior. Any fixed nonnegative constants preserve the posterior;
the count approximation affects efficiency only.

The multiplier 11 uses the shape-9 reference approximation to Gamma
information. When the log mean varies at fixed observation SD, the exact
expected information is `4 alpha^2 trigamma(alpha) - 3 alpha`, whose
large-shape expansion begins `alpha + 2 + 2/(3 alpha)`. Actual conditional
shapes vary across observations, so 11 is not their exact information.

This reparameterization cannot add independent occasion levels, remove a
posterior tail, or make one-occasion two-facet components identifiable.
One-occasion data retain the existing appropriate one-facet analysis paths.
New sampled and transformed coordinates require complete diagnostics and
independent density/gradient checks; a mathematically valid map does not
by itself establish numerical or inferential accuracy.

## Cell coordinates for the two occasion interactions

*Coordinates of the recorded fits, used until 2026-12-25. For the present ones see
[Coordinates of the sampler](#coordinates-of-the-sampler).*

The program of the recorded fits samples the person side and the occasion side of
the model in other coordinates than the two preceding sections describe. The
priors, the likelihood and every estimand are unchanged. The toolbox wrote this
program from the collapsed one. Its text is
kept with the development tests, and in this section "the emitted
program" means that text. What its checks establish, and what they do not, is
stated at the end of this section.

### Why

In the collapsed program each occasion interaction is sampled as zero-sum
deviations over its observed levels. With two or three occasions those
coordinates mix a direction the data determine (how a participant's occasions
differ) with one that only the prior informs (the mean of that participant's
occasion effects, which trades off against the person effect). The step size
must suit the first kind of direction while the trajectory must cross the
second, and the mismatch grows with the number of trials per cell.

### Full grids

In the model each observed person-by-occasion cell and each observed
trial-by-occasion cell has its own effect, independent between cells. The
cell-coordinate program gives an effect to every cell of the full grids: all
`N` participants by all `O` occasions, and all `T` trial levels by all `O`
occasions. An effect of a cell without observations enters no likelihood term
and is independent of every other effect under the prior, so sampling it
integrates over it. The joint distribution of the observed scores, the
hyperparameters, the coefficients and the effects of the observed cells is
therefore the one of the model. This needs the data indices of the two
interactions to number exactly the observed cells; the program checks that when
it reads the data and rejects other data.

### Totals

Split each full grid into its grand mean, its row deviations, its column
deviations and a doubly centered remainder. For independent, identically
distributed cells these four parts are independent, and a mean over `n` cells
has the covariance of one cell divided by `n`. Write `Sigma_P` for the leading
2 by 2 block of the person covariance (the two log-mean columns), and
`Sigma_O`, `Sigma_T`, `Sigma_PT`, `Sigma_PO`, `Sigma_TO` for the covariances
of one level of the other five blocks. The program keeps the following
coordinates.

| Coordinate | Content | Covariance of its random part |
|---|---|---|
| Person total, one per participant | coefficient part, person effect, row mean of that participant's person-by-occasion cells, and the level means of the trial totals, of the occasion effects and of the person-by-trial effects | `Sigma_P + Sigma_PO / O` in the two log-mean columns |
| Occasion total, zero-sum over occasions | deviation of the occasion effect, column deviations of both grids | `Sigma_O + Sigma_PO / N + Sigma_TO / T` per isometric coordinate |
| Trial total, zero-sum over trial levels | deviation of the trial effect, row deviation of the trial-by-occasion grid | `Sigma_T + Sigma_TO / O` per isometric coordinate |
| Person-by-trial deviation | as in the preceding section | `Sigma_PT` |
| Doubly centered person-by-occasion grid | `(N - 1)(O - 1)` isometric coordinates | `Sigma_PO` each |
| Doubly centered trial-by-occasion grid | `(T - 1)(O - 1)` isometric coordinates | `Sigma_TO` each |

The level mean of the trial totals has covariance
`(Sigma_T + Sigma_TO / O) / T` and carries the grand mean of the
trial-by-occasion grid. Three level means therefore enter the person totals
with the intercept column (trial totals, occasion effects, person-by-trial
effects), where the collapsed program had five, and the collapsed coefficient
prior of the person totals is the one of the section on person moderator
directions with those three blocks.

The cell total of participant `p` at occasion `o` is the person total plus the
occasion total plus the doubly centered person-by-occasion remainder. The log
mean of an observation is its cell total plus the trial total, the
person-by-trial deviation and the trial-by-occasion remainder of its trial
level and occasion. The log residual SD is the person log-SD total, as before.

### Sampled coordinates of the cells

For participant `p`, stack the `2 O` cell totals of the two events, minus
their origins, in `y_p`. Let

\[
 V=\Sigma_P\otimes\mathbf 1\mathbf 1^\mathsf{T}+\Sigma_{PO}\otimes I,\qquad
 D_p=\operatorname{diag}(11\,n_{p,o,e}),
\]

where `n` counts the observations of a cell (zero for a cell without
observations), and let `L_p` be the lower Cholesky factor of `V^{-1} + D_p`.
The program samples `u_p` and sets

\[
 y_p=L_p^{-\mathsf{T}}u_p .
\]

`V` is the covariance of the person effect plus the person-by-occasion effect
of one participant. It is a nominal covariance: it leaves out the occasion
totals and the coefficient part, which the cell totals also contain. The map
is linear in `u_p` for fixed hyperparameters and bijective for any positive
definite `V` and finite nonnegative constants, so the choice of `V` and of the
constants affects efficiency only. Its log Jacobian,
`-sum(log diag L_p)` per participant, depends on the hyperparameters and is
added to the target. With

\[
 V^{-1}=\Sigma_{PO}^{-1}\otimes\Bigl(I-\tfrac1O\mathbf 1\mathbf 1^\mathsf{T}\Bigr)
 +(\Sigma_{PO}+O\,\Sigma_P)^{-1}\otimes\tfrac1O\mathbf 1\mathbf 1^\mathsf{T}
\]

only two 2 by 2 inverses are needed. Where a cell has many observations the
sampled coordinate is close to that cell's total in units of its own precision;
for a cell without observations it is the prior-whitened coordinate.

The prior of the cell totals is evaluated exactly through the split above: the
row means over occasions are the person totals; the mean over participants of
the occasion contrasts gives the occasion totals; what remains is the doubly
centered grid. That map from the `2 N O` cell totals is linear, bijective and
fixed, so its Jacobian is a constant.

The person log residual-SD totals are sampled directly, as deviations from the
prior center of their intercept. The trial totals, the person-by-trial
deviations and the doubly centered trial-by-occasion grid keep the symmetric
partial noncentering of the preceding section; for the grid, the information
constant of an isometric coordinate is 11 times the sum over cells of the cell
count times the squared entries of the two isometries.

### Where a chain starts

Each SD is a fixed start scale times a sampled positive unit parameter, which
shifts the log SD by a constant. Initial values are drawn within 0.1 of zero on
the unconstrained scale. The whitened coordinates carry a multiplier of 17.3,
so that they start with unit variance. The SDs of the blocks sampled in
whitened coordinates start at 0.1 over the root of the mean information
constant of the block, capped at the scale of their prior; the occasion SDs
start at the scale of their prior; the SDs of the person log residual-SD
effects start at 0.1, or at the scale of their prior if that is smaller. A
chain then starts near the model without random effects. The earlier start,
SDs near 1 with coordinates near zero, made small SDs far more probable than
the starting ones and could carry SDs to numerical zero in the first warmup
iterations. The origins of the cell totals and of the log-SD totals are the
intercept prior centers, which are data. The start scales, the multiplier and
the origins add no term to the target.

### Generated quantities

The coefficients are a joint conditional draw given the person totals in the
design directions, as in the section on person moderator directions, with
three level means. Their conditional mean and covariance are reported as
before, and the argument for the exact zeros of that covariance is unchanged:
it uses the person design only, for any covariance of the person totals and of
the level means.

The person effects in the two log residual-SD columns are the log-SD totals
minus the coefficient part of the same draw. In the two log-mean columns the
sampled total, minus the coefficient part and the three level means, is the
person effect plus the row mean of that participant's person-by-occasion
cells. The two are split by a draw from their Gaussian conditional
distribution given that sum and the log-SD effects: an unconditional draw of
both terms, corrected by the regression of the row mean on the gap between the
sampled value and the drawn one. The occasion effects are split in the same
way from the occasion totals, which also carry the column deviations of the
two grids; their level mean comes from the joint draw with the coefficients.
The other plain effects are not regenerated.

### Verification and limits

These statements describe checks of the emitted program on small test designs
and on simulated datasets. For estimation and recovery, see the [coefficient-specific results](gamma_dynamic_twofacet_validation.md).

**Log density.** The emitted program is compiled and its log density (CmdStan
`log_prob`, 60 draws per design) is compared with a dense reference of the
plain model that rebuilds the kept coordinates from the sampled ones with its
own algebra (the test helper `PsyRATGammaDifftrtDensityReference`). The two
agree up to a constant within 1.1e-11 on seven designs with two and three
occasions, complete and incomplete, with one and two moderators, for both
analyses; for the threaded text; under the stage-5 prior with the earlier
constants supplied as data; and, while the toolbox still wrote this program, with
supplied priors. The reported conditional
moments of the coefficients agree with dense Gaussian conditioning, and the
coefficient outputs are the stated entries of the coefficient matrix
(`TestGammaDifftrtCellCoordIdentity`).

**Regenerated effects.** At three fixed states of the sampled coordinates,
8,000 repeated draws of the coefficients, the person effects and the occasion
effects agree with their Gaussian conditional distribution given the kept
coordinates, entry by entry in means and covariances, within 3.2 standard
errors. This comparison is statistical: an error that changes a conditional
variance by less than about 8 percent passes at that number of draws.
A second comparison has no such limit. The regenerated effects are a linear
function of the standard normal numbers that the program draws. A second build
of the same program, with four added lines, also writes those numbers. The
linear map is solved from 300 repeated draws, and the conditional means and
covariances that it implies are compared with dense Gaussian conditioning. At
six states the largest difference is 9e-15, against a tolerance of 1e-9
(`TestGammaDifftrtRegenerationMap`).

**Controls.** Twenty-five variants of the program that each change one
statement are detected by the check named for them, and variants of the
generated quantities leave the other checks intact
(`TestGammaDifftrtCellCoordControls`). One of them, a wrong
divisor in a participant's mean occasion interaction (the square root of the
number of participants for that of the number of occasions), is judged by the
comparison on the same random numbers. How far it moves the repeated-draw check
depends on the state, and one recorded run (CmdStan 2.36.0) gave 4.6 standard
errors where 5 are required. On the same random numbers it changes a covariance
by .0008 to .017 at three states, at least 700,000 times the tolerance.

**Sampling.** Six fits with four chains each (1,000 warmup and 2,000 sampling
iterations, CmdStan 2.38.0) were run outside the toolbox on five simulated
datasets of 16,000 to 27,344 scores with 48 to 80 participants. Four datasets
have two occasions; one has twelve, with a third of the participant-by-occasion
cells unobserved. The fitted program text lacked the check of the interaction
indices and differed in one comment; with the same data, seed and settings the
program emitted at the time of that comparison gave byte-identical draws. The
emitted program now also writes the joint log likelihood of the scores (three
output columns); without the block that writes them, its text is the program of
commit de6d7e5 byte for byte. `TestGammaDifftrtCellCoordIdentity`
checks this and requires runs of the two texts with the same data, seed and
settings to agree value for value in every column they share. Under the stage-5 prior on the
three archived inputs (two with two occasions, and the twelve-occasion one),
every sampling iteration took 63 leapfrog steps (the archived fits of the
collapsed program took 255) with no divergent transition, and of 345
comparisons of posterior quantiles with the archived fits, 11 differed by more
than two standard errors (about 16 expected by chance) and 1 by more than
three (about 1 expected). Under the default prior, on one archived
two-occasion input, on a two-occasion design with large cells in which some
participants lack the second occasion, and on a like design whose
within-person coefficient of variation is 0.9, no chain of 12 failed or
stalled, every sampling iteration took 63 leapfrog steps, and there was no
divergent transition; over the hyperparameters and coefficients the smallest
effective sample size was 766 of 8,000 draws and the largest potential scale
reduction factor 1.008, both on the last dataset, whose warmup took about a
tenth longer per score than that of the other large-cell design.

**Sampling at the size of an intended application.** Four further fits were
run outside the toolbox on one simulated dataset of 151 participants, two
occasions and 116,023 scores, in which 8 participants lack the second occasion,
with four chains of 1,000 warmup and 500 sampling iterations: two seeds under
each of two values of the adaptation target (CmdStan's `adapt_delta`). No
chain failed and no sampling transition diverged in any of the four. Under the
value that the toolbox uses by default for the Gamma family of these analyses
(0.95), the chains adapted to step sizes of 0.045 to 0.050; in each fit one
chain took 63 leapfrog steps in every sampling iteration and three took 127,
and the fits took 3.2 and 3.4 hours. With the adaptation target lowered to
0.90 and nothing else changed, the step sizes were 0.057 to 0.067, all eight
chains took 63 steps, and the fits took 2.2 hours each. Over the
hyperparameters and coefficients, the bulk effective sample size of the 2,000
draws had a median of 2,069 and 2,043 under 0.95 and of 1,806 and 1,941 under
0.90. These are rank-normalized statistics as CmdStan reports them and are not
comparable with the effective sample sizes of the paragraph above, which come
from another estimator. The smallest value, for the cross-event correlation of
the person-by-trial effects, was 287 and 376 under 0.95 and 237 and 243 under
0.90, with potential scale reduction factors of 1.025 and 1.003, and of 1.031
and just under 1.01. With 500 draws per chain that quantity therefore fell short of the
usual criteria (a potential scale reduction factor below 1.01 and a bulk
effective sample size of at least 400) in all four fits. Under 0.90 one or
both person-by-trial SDs fell short as well (in one fit a bulk effective
sample size of 397 for the first event and a potential scale reduction factor
of 1.013 for the second; in the other a potential scale reduction factor of
1.013 for the second event); under 0.95 they did not. With the 16 chains of
the four fits pooled, the potential scale reduction factor is 1.014 for that
correlation and below 1.01 for every other hyperparameter and coefficient.
Each draw holds 111,092 values, of which 106,632 are sampled person-by-trial
coordinates. The difference in time comes from the number of leapfrog steps,
which changes at fixed values of the step size. On five smaller simulated
two-occasion datasets of 5,294 to 27,344 scores, fitted under both values, the
lower target changed the leapfrog steps of the slowest chain by factors of
0.57 to 1.83 (0.87 to 1.83 over four seeds on one of them), so its effect on
the time of a fit depends on where the step sizes of that fit fall. The target
of 0.95 was adopted on 2026-11-18 and is the default of the toolbox.

**Limits.** The dense reference places the two occasion interactions on full
grids as the program does, so their agreement cannot test the equivalence with
the observed-level layout. That rests on the argument given under "Full
grids", on the check of its precondition, and on the agreement of the fits
with the archived fits of the collapsed program, one of them on an incomplete
design. None of these checks establishes calibration or recovery, and at that time
no fit had been run with three occasions or on observed data. At the size of an intended
application the four fits used one simulated dataset, with two seeds under
each value of the adaptation target, and were run
outside the toolbox, built with a compiler option the toolbox does not use
and with four chains in parallel at low scheduling priority, so their times
are not toolbox times, and reading the output, the convergence table and the
summaries have not been exercised at that size. A chain starts the person
log residual-SD totals at the reference dispersion; one dataset far from it
was fitted. The sampling results are for at most two seeds per dataset and
setting at the size of an intended application, and four at the lower value
and one at the default on one smaller dataset, and say nothing about how often
a chain could still fail. At that
size the fits had 500 draws per chain; the usual criteria at 2,000 draws per
chain and designs between 27,344 and 116,023 scores were not examined.
