#!/usr/bin/env python3
"""Extended-precision references for the Gamma analyses 15/16 oracle.

PURPOSE
-------
tests/helpers/PsyRATGamma1516Oracle.m evaluates, in MATLAB double precision, every
quantity that analyses 15 and 16 report at one set of parameter values. This script
evaluates the same quantities in extended-precision decimal arithmetic at a fixed list
of parameter sets and stores them to 30 significant digits. The MATLAB oracle is then
compared with numbers that share neither MATLAB numerics, nor the oracle's algebraic
route, nor any production code.

INDEPENDENCE
------------
This script was written from the mathematical specification only:
  documentation/gamma_dynamic_twofacet_derivation.md, sections 1 to 5.
It imports nothing from the toolbox and reads no toolbox file. It deliberately uses
routes that differ from the MATLAB oracle:

  quantity                      MATLAB oracle                 this script
  ----------------------------  ----------------------------  ------------------------------
  seven mean components         iterated finite differences   (a) alternating inclusion-
                                in a cancellation-free form       exclusion sum of the pair
                                                                  covariance F(S) (section 2,
                                                                  first display), and
                                                              (b) the support-union sum over
                                                                  the 63 nonempty subsets of
                                                                  the six blocks (section 2,
                                                                  second display);
                                                              (a) and (b) must agree
  universe, relative and        section 5 divisors and the    explicit enumeration of every
  absolute error variances      allocation table              pair of cells of two scores,
                                                              from the DEFINITIONS of the
                                                              three universes (see
                                                              score_covariance below); the
                                                              section 5 formulas are computed
                                                              as well and must agree

Extended precision makes route (a) safe: the alternating sum loses digits to
cancellation in double precision, but not at 60 working digits.

ARITHMETIC BACKEND
------------------
If mpmath is importable the script uses it (mp.dps = WORKING_DIGITS). Otherwise it uses
the Python standard library `decimal` module at the same working precision; `decimal`
implements correctly rounded exp and sqrt at any precision, which is all these formulas
need (expm1(x) is formed as exp(x) - 1 at the working precision, which costs at most a
few of the 60 working digits for the arguments used here). The backend actually used is
recorded in the output file. Run with `--compare-backends` on a machine that has mpmath
to confirm that the two backends agree to the stored 30 digits.

INPUTS ARE EXACT DOUBLES
------------------------
Every parameter value is a Python float. Before any arithmetic it is converted exactly
(Decimal(float) and mpf(float) are exact conversions), so the reference is the value of
the formulas AT the IEEE double that MATLAB also receives from the JSON file, not at a
nearby decimal.

USAGE
-----
  python3 generate_gamma1516_oracle_reference.py            # write the JSON next to this file
  python3 generate_gamma1516_oracle_reference.py --check    # recompute and compare with the file
  python3 generate_gamma1516_oracle_reference.py --compare-backends

The parameter list is fixed in this file (hand-specified sets plus draws from a seeded
generator, rounded to four decimals), so the output is reproducible.

REVISION OF 2026-11-19 (after the statistical review of the unit)
-----------------------------------------------------------------
  - Four cases were appended: all cross-event correlations at 1 - 1e-6, 1 - 1e-9 and
    1 - 1e-12 with near-coincident means and SDs, and exactly coincident events. The
    stored values of the first 26 cases did not change.
  - A case is flagged "ill_conditioned" when the plain contrast K1 + K2 - 2C has a
    condition number above 1e4. For those cases the file also stores the values that
    the A2 summary comparison needs ("summary": the group quantities on the grid
    z = -1, 0, 1 and three participants), because production is compared with stored
    values there and not with a double-precision evaluation.
  - Every coefficient block says whether it was obtained by enumeration of cell pairs
    ("enumerated": true) or from the section 5 formulas only (false: a participant
    with a fractional median trial count).
  - The double-precision mirror now follows the revised MATLAB oracle: both contrast
    routes, the choice between them, and the regrouped projection. Its deviations are
    stored per case ("double_mirror").
  - After the second review four more near-coincident cases were appended (a log-scale
    SD above 1, unequal trial counts, one well-conditioned block among ill-conditioned
    ones, an exact zero SD). The stored values of the first 30 cases did not change.
"""

import argparse
import itertools
import json
import math
import os
import random
import sys
from decimal import Decimal, getcontext

WORKING_DIGITS = 60   # digits carried in every operation
STORED_DIGITS = 30    # significant digits written to the JSON file
AGREE_DIGITS = 40     # internal agreement required between independent routes

# The six Gaussian blocks of the log-mean and the facet indices each one carries
# (specification section 1). Order is the one used throughout: P, O, T, PO, PT, OT.
BLOCKS = ("P", "O", "T", "PO", "PT", "OT")
SUPPORT = {
    "P": frozenset("P"),
    "O": frozenset("O"),
    "T": frozenset("T"),
    "PO": frozenset("PO"),
    "PT": frozenset("PT"),
    "OT": frozenset("OT"),
}
# The seven observed-scale components, in reporting order.
COMPONENTS = ("P", "O", "T", "PO", "PT", "OT", "POT")
KINDS = ("CE", "CS", "CES")


# --------------------------------------------------------------------------------------
# Arithmetic backends
# --------------------------------------------------------------------------------------
class DecimalBackend:
    """Python standard-library decimal arithmetic at a fixed working precision."""

    name = "python-decimal"

    def __init__(self, digits):
        getcontext().prec = digits

    @staticmethod
    def exact(x):
        # Decimal(int) and Decimal(float) are exact conversions.
        return Decimal(x)

    @staticmethod
    def exp(x):
        return x.exp()

    @staticmethod
    def sqrt(x):
        return x.sqrt()

    @staticmethod
    def text(x, digits):
        return format(x, ".{}e".format(digits - 1))

    @staticmethod
    def to_float(x):
        return float(x)


class MpmathBackend:
    """mpmath arithmetic at a fixed working precision."""

    name = "mpmath"

    def __init__(self, digits):
        import mpmath  # imported here so that the module is optional

        self._mp = mpmath
        mpmath.mp.dps = digits

    def exact(self, x):
        return self._mp.mpf(x)  # exact for int and float

    def exp(self, x):
        return self._mp.exp(x)

    def sqrt(self, x):
        return self._mp.sqrt(x)

    def text(self, x, digits):
        return self._mp.nstr(x, digits, min_fixed=0, max_fixed=0, strip_zeros=False)

    @staticmethod
    def to_float(x):
        return float(x)


def make_backend(prefer="auto"):
    if prefer in ("auto", "mpmath"):
        try:
            return MpmathBackend(WORKING_DIGITS)
        except ImportError:
            if prefer == "mpmath":
                raise
    return DecimalBackend(WORKING_DIGITS)


# --------------------------------------------------------------------------------------
# Model quantities (specification sections 1 to 4)
# --------------------------------------------------------------------------------------
def moderator_terms(z):
    """Predictor terms at moderator values z: [z1] or [z1, z2, z1*z2] (section 1)."""
    if len(z) == 1:
        return [z[0]]
    if len(z) == 2:
        return [z[0], z[1], z[0] * z[1]]
    raise ValueError("one or two moderators")


def linear_predictor(B, intercept, slopes, z):
    """intercept_e + sum_k slopes[2k+e] * term_k, for e = 0, 1.

    The slope vector is interleaved as the Stan program emits b_dim and b_sigma_dim:
    [event1 term1, event2 term1, event1 term2, event2 term2, ...]. The product term
    z1*z2 is formed in extended precision from the exact doubles z1 and z2.
    """
    zx = [B.exact(v) for v in z]
    terms = [zx[0]] if len(zx) == 1 else [zx[0], zx[1], zx[0] * zx[1]]
    if len(slopes) != 2 * len(terms):
        raise ValueError("slope vector has the wrong length")
    out = []
    for e in range(2):
        value = B.exact(intercept[e])
        for k, term in enumerate(terms):
            value += B.exact(slopes[2 * k + e]) * term
        out.append(value)
    return out


class Model:
    """Log-scale second moments and observed-scale pair covariances at one profile."""

    def __init__(self, B, params, z):
        self.B = B
        sd = {
            "P": params["sd_id"][0:2],
            "O": params["sd_occ"],
            "T": params["sd_trl"],
            "PO": params["sd_oid"],
            "PT": params["sd_tid"],
            "OT": params["sd_to"],
        }
        rho = {
            "P": params["cor_id"][0][1],
            "O": params["cor_o"],
            "T": params["cor_t"],
            "PO": params["cor_po"],
            "PT": params["cor_pt"],
            "OT": params["cor_ot"],
        }
        # c[(e, f)][A] = Cov(U_{A,e}, U_{A,f}): the variance for e == f (section 2) and
        # rho_A * s_{A,1} * s_{A,2} for e != f (section 3).
        self.c = {}
        for e in range(2):
            for f in range(2):
                block = {}
                for A in BLOCKS:
                    s_e = B.exact(sd[A][e])
                    s_f = B.exact(sd[A][f])
                    block[A] = s_e * s_f if e == f else B.exact(rho[A]) * s_e * s_f
                self.c[(e, f)] = block
        self.alpha = linear_predictor(B, params["b"], params["b_dim"], z)
        self.ell = linear_predictor(B, params["b_sigma"], params["b_sigma_dim"], z)
        two = B.exact(2)
        # m_e = exp(alpha_e + V_e / 2), V_e = total log-scale variance (section 2).
        self.V = [sum(self.c[(e, e)][A] for A in BLOCKS) for e in range(2)]
        self.m = [B.exp(self.alpha[e] + self.V[e] / two) for e in range(2)]
        self.scale_sd = [B.exact(params["sd_id"][2]), B.exact(params["sd_id"][3])]

    # ---- pair covariance of two conditional means sharing exactly the indices in S ----
    def F(self, e, f, S):
        """F_{ef}(S) = m_e m_f expm1(sum of c_A over blocks A whose indices lie in S)."""
        B = self.B
        total = B.exact(0)
        for A in BLOCKS:
            if SUPPORT[A] <= S:
                total += self.c[(e, f)][A]
        return self.m[e] * self.m[f] * (B.exp(total) - B.exact(1))

    # ---- route (a): alternating inclusion-exclusion sum (section 2, first display) ----
    def component_inclusion_exclusion(self, e, f, S):
        S = frozenset(S)
        total = self.B.exact(0)
        for r in range(len(S) + 1):
            for subset in itertools.combinations(sorted(S), r):
                sign = -1 if (len(S) - r) % 2 else 1
                total += sign * self.F(e, f, frozenset(subset))
        return total

    # ---- route (b): support-union sum over the 63 nonempty subsets of the six blocks ----
    def components_support_union(self, e, f):
        B = self.B
        out = {name: B.exact(0) for name in COMPONENTS}
        q = {A: B.exp(self.c[(e, f)][A]) - B.exact(1) for A in BLOCKS}
        for r in range(1, 7):
            for J in itertools.combinations(BLOCKS, r):
                union = frozenset().union(*(SUPPORT[A] for A in J))
                name = "".join(ch for ch in "POT" if ch in union)
                product = self.m[e] * self.m[f]
                for A in J:
                    product *= q[A]
                out[name] += product
        return out

    def components(self, e, f):
        """Seven components: route (b) is stored, route (a) must agree with it.

        Route (b) is a sum without cancellation, so it also returns exact zeros (for
        example C_POT when every cross-event correlation is zero), where route (a)
        returns a residue of the order of the working precision. The two routes must
        agree to AGREE_DIGITS relative digits, or to the working precision relative to
        the total covariance scale m_e m_f exp(sum of all c_A) when both are zero.
        """
        a = {name: self.component_inclusion_exclusion(e, f, name) for name in COMPONENTS}
        b = self.components_support_union(e, f)
        scale = self.m[e] * self.m[f] * self.B.exp(sum(abs(x) for x in self.c[(e, f)].values()))
        for name in COMPONENTS:
            require_agreement(self.B, a[name], b[name],
                              "component {} ({}, {})".format(name, e, f), scale)
        return b

    # ---- observation variances (section 4) ----
    def observation_variance(self, target, scale_effect=None):
        B = self.B
        two = B.exact(2)
        out = []
        for e in range(2):
            if target == "population_marginal":
                # E[sigma^2] for log sigma ~ N(ell, s_W^2): exp(2 ell + 2 s_W^2).
                out.append(B.exp(two * self.ell[e] + two * self.scale_sd[e] * self.scale_sd[e]))
            elif target == "typical_person":
                out.append(B.exp(two * self.ell[e]))
            elif target == "participant":
                out.append(B.exp(two * (self.ell[e] + B.exact(scale_effect[e]))))
            else:
                raise ValueError(target)
        return out


def require_agreement(B, a, b, label, scale=None):
    """Two extended-precision routes must agree to AGREE_DIGITS relative digits.

    When `scale` is given, a difference below 10^-(WORKING_DIGITS - 10) times that
    scale is also accepted: this covers a result that is exactly zero by one route and a
    cancellation residue by the other.
    """
    bound = max(abs(a), abs(b)) * B.exact(10) ** (-AGREE_DIGITS)
    if scale is not None:
        bound = max(bound, abs(scale) * B.exact(10) ** (-(WORKING_DIGITS - 10)))
    if abs(a - b) > bound:
        raise AssertionError("routes disagree for {}: {} vs {}".format(label, a, b))


# --------------------------------------------------------------------------------------
# Definitions of the three universes by enumeration of cell pairs
# --------------------------------------------------------------------------------------
def score_covariance(model, Q, counts, nocc, a, b):
    """Covariance of two observed difference scores, by enumeration of all cell pairs.

    A score is the mean of event 1 over nocc occasions and the first counts[0] trial
    levels, minus the mean of event 2 over the same occasions and the first counts[1]
    trial levels (section 1: nested shared trials, shared occasions). A score is
    described by three labels (person, occasion_set, trial_set). Two cells share
      P when the person labels are equal;
      O when the occasion-set labels are equal and the occasion positions are equal;
      T when the trial-set labels are equal and the trial positions are equal.
    The covariance of two observations is F_{ef}(S) for the shared index set S, plus the
    observation variance Q_e when the two observations are the same observation
    (sections 2 to 4: observation errors are independent of everything else).
    Nothing here uses the divisors or the overlap multiplier of section 5.
    """
    B = model.B
    same_person = a[0] == b[0]
    same_occ_set = a[1] == b[1]
    same_trial_set = a[2] == b[2]
    same_score = same_person and same_occ_set and same_trial_set
    # Count the cell pairs of each (event, event, shared set) pattern with integers.
    tally = {}
    same_observation = [0, 0]
    for e in range(2):
        for f in range(2):
            for o1 in range(nocc):
                for o2 in range(nocc):
                    share_o = same_occ_set and o1 == o2
                    for t1 in range(counts[e]):
                        for t2 in range(counts[f]):
                            share_t = same_trial_set and t1 == t2
                            S = frozenset(
                                ch for ch, flag in (("P", same_person), ("O", share_o), ("T", share_t)) if flag
                            )
                            tally[(e, f, S)] = tally.get((e, f, S), 0) + 1
                            if same_score and e == f and o1 == o2 and t1 == t2:
                                same_observation[e] += 1
    sign = (1, -1)
    total = B.exact(0)
    for (e, f, S), n in tally.items():
        weight = B.exact(sign[e] * sign[f] * n) / B.exact(counts[e] * counts[f] * nocc * nocc)
        total += weight * model.F(e, f, S)
    for e in range(2):
        if same_observation[e]:
            total += B.exact(same_observation[e]) * Q[e] / B.exact((counts[e] * nocc) ** 2)
    return total


def universe_by_enumeration(model, Q, counts, nocc, kind):
    """Universe-score, relative and absolute error variances from their definitions.

    Facets: occasions are FIXED for CE (consistency), trials are FIXED for CS
    (stability), neither is fixed for CES (combined). Four scores are defined on two
    persons (p, q) and two independent draws (R, R') of the random facet conditions,
    with the fixed conditions F common to all four:

        X1 = score(p; R, F)   X2 = score(p; R', F)
        X3 = score(q; R, F)   X4 = score(q; R', F)

    Then, with tau_p = E[X | p, F] the universe score and Delta = X - tau_p,
        universe  U   = E[Var_p(tau_p | F)]            = Cov(X1, X2) - Cov(X1, X4)
        absolute  s2A = E[Var(X | p, F)]               = Var(X1)     - Cov(X1, X2)
        common    s2C = variance of the part of Delta that is the same for every person
                                                       = Cov(X1, X3) - Cov(X1, X4)
        relative  s2R = s2A - s2C.
    """
    if kind == "CE":      # occasion set fixed, trial set random
        x1, x2 = ("p", "F", "R"), ("p", "F", "R'")
        x3, x4 = ("q", "F", "R"), ("q", "F", "R'")
    elif kind == "CS":    # trial set fixed, occasion set random
        x1, x2 = ("p", "R", "F"), ("p", "R'", "F")
        x3, x4 = ("q", "R", "F"), ("q", "R'", "F")
    elif kind == "CES":   # both random
        x1, x2 = ("p", "R", "R"), ("p", "R'", "R'")
        x3, x4 = ("q", "R", "R"), ("q", "R'", "R'")
    else:
        raise ValueError(kind)
    c11 = score_covariance(model, Q, counts, nocc, x1, x1)
    c12 = score_covariance(model, Q, counts, nocc, x1, x2)
    c13 = score_covariance(model, Q, counts, nocc, x1, x3)
    c14 = score_covariance(model, Q, counts, nocc, x1, x4)
    universe = c12 - c14
    absolute = c11 - c12
    relative = absolute - (c13 - c14)
    return universe, relative, absolute


def universe_by_formula(B, var, cov, Q, counts, nocc, kind):
    """Section 5: projected contrast components and the allocation table.

    Valid for positive fractional trial counts as well (the effective-count projection
    that section 1 discloses), which enumeration cannot represent.
    """
    n1, n2 = B.exact(counts[0]), B.exact(counts[1])
    no = B.exact(nocc)
    two = B.exact(2)
    h = B.exact(1) / max(n1, n2)                     # min(n1, n2) / (n1 n2)
    D = {}
    D["P"] = var[0]["P"] + var[1]["P"] - two * cov["P"]
    D["O"] = (var[0]["O"] + var[1]["O"] - two * cov["O"]) / no
    D["PO"] = (var[0]["PO"] + var[1]["PO"] - two * cov["PO"]) / no
    D["T"] = var[0]["T"] / n1 + var[1]["T"] / n2 - two * h * cov["T"]
    D["PT"] = var[0]["PT"] / n1 + var[1]["PT"] / n2 - two * h * cov["PT"]
    D["OT"] = (var[0]["OT"] / n1 + var[1]["OT"] / n2 - two * h * cov["OT"]) / no
    D["E"] = ((var[0]["POT"] + Q[0]) / n1 + (var[1]["POT"] + Q[1]) / n2
              - two * h * cov["POT"]) / no
    if kind == "CE":
        universe, relative, extra = D["P"] + D["PO"], D["PT"] + D["E"], D["T"] + D["OT"]
    elif kind == "CS":
        universe, relative, extra = D["P"] + D["PT"], D["PO"] + D["E"], D["O"] + D["OT"]
    elif kind == "CES":
        universe = D["P"]
        relative = D["PT"] + D["PO"] + D["E"]
        extra = D["T"] + D["O"] + D["OT"]
    else:
        raise ValueError(kind)
    return universe, relative, relative + extra


def is_whole(x):
    return float(x).is_integer()


def coefficient_block(B, model, var, cov, Q, counts, nocc):
    """All reported coefficient quantities for the three kinds at one design.

    The returned dictionary carries "enumerated": True when the universe-score, relative
    and absolute error variances were obtained by enumeration of cell pairs (whole trial
    counts) and confirmed against the section 5 formulas, and False when only the
    formulas could be evaluated (a fractional effective trial count). A formula-only
    block checks MATLAB arithmetic against decimal arithmetic of the SAME formula; it is
    not a check against the definition.
    """
    out = {}
    scale = model.m[0] * model.m[0] + model.m[1] * model.m[1]
    enumerated = is_whole(counts[0]) and is_whole(counts[1])
    for kind in KINDS:
        U, R, A = universe_by_formula(B, var, cov, Q, counts, nocc, kind)
        if enumerated:
            ints = (int(counts[0]), int(counts[1]))
            Ue, Re, Ae = universe_by_enumeration(model, Q, ints, int(nocc), kind)
            require_agreement(B, U, Ue, "universe " + kind, scale)
            require_agreement(B, R, Re, "relative " + kind, scale)
            require_agreement(B, A, Ae, "absolute " + kind, scale)
            route = "enumeration of cell pairs, confirmed against the section 5 formulas"
        else:
            route = "section 5 formulas only (fractional effective trial count)"
        # Single-observation ICCs: one trial per event and one occasion (section 5).
        U1, R1, A1 = universe_by_formula(B, var, cov, Q, (1, 1), 1, kind)
        U1e, R1e, A1e = universe_by_enumeration(model, Q, (1, 1), 1, kind)
        require_agreement(B, U1, U1e, "single-observation universe " + kind, scale)
        require_agreement(B, R1, R1e, "single-observation relative " + kind, scale)
        require_agreement(B, A1, A1e, "single-observation absolute " + kind, scale)
        out[kind] = {
            "universe": U,
            "relative_error": R,
            "absolute_error": A,
            "G": U / (U + R),
            "D": U / (U + A),
            "SEM_relative": B.sqrt(R),
            "SEM_absolute": B.sqrt(A),
            "ICC_G": U1 / (U1 + R1),
            "ICC_D": U1 / (U1 + A1),
            "_route": route,
        }
    out["enumerated"] = enumerated
    return out


def participant_counts(B, cell_counts):
    """Median of a participant's trial counts over the occasions attended, per event.

    Owner ruling of 2026-11-16 (R4 section 1.4). An occasion that the participant did
    not attend is entered as 0 in cell_counts and does not take part. The median of an
    even number of counts is the mean of the two middle counts; it is not rounded.
    """
    out = []
    for counts in cell_counts:
        attended = sorted(c for c in counts if c > 0)
        k = len(attended)
        if k == 0:
            raise ValueError("participant attended no occasion")
        if k % 2:
            out.append(float(attended[k // 2]))
        else:
            out.append((attended[k // 2 - 1] + attended[k // 2]) / 2.0)
    return out


# A case is flagged ill-conditioned when the plain double-precision contrast
# K1 + K2 - 2C would lose more than four digits in some component.
ILL_CONDITIONED_ABOVE = 1e4


def profile_reference(B, params, z, design):
    """Group quantities at one moderator profile and one design, both surface targets."""
    model = Model(B, params, z)
    two = B.exact(2)
    var = [model.components(e, e) for e in range(2)]
    cov = model.components(0, 1)
    contrast = {s: var[0][s] + var[1][s] - two * cov[s] for s in COMPONENTS}
    # Total variance of each conditional mean and of their difference, from the
    # lognormal second moments directly (not from the components).
    total = [model.F(e, e, frozenset("POT")) for e in range(2)]
    total_cov = model.F(0, 1, frozenset("POT"))
    for e in range(2):
        require_agreement(B, total[e], sum(var[e].values()), "total variance, event", total[e])
    require_agreement(B, total_cov, sum(cov.values()), "total covariance",
                      model.m[0] * model.m[1])

    ref = {
        "alpha": model.alpha,
        "log_sigma": model.ell,
        "mean": model.m,
        "event_variance": [[var[e][s] for s in COMPONENTS] for e in range(2)],
        "covariance": [cov[s] for s in COMPONENTS],
        "contrast_variance": [contrast[s] for s in COMPONENTS],
        "total_variance": total,
        "total_covariance": total_cov,
        "total_contrast_variance": total[0] + total[1] - two * total_cov,
    }
    # Per component: (sum of magnitudes) / |result| of K1 + K2 - 2C, the factor by which
    # double-precision rounding of that plain expression is amplified. 1 for an exact zero.
    conds = []
    for s in COMPONENTS:
        if contrast[s] != 0:
            conds.append((var[0][s] + var[1][s] + two * abs(cov[s])) / abs(contrast[s]))
        else:
            conds.append(B.exact(1))
    ref["contrast_condition_numbers"] = conds
    ref["contrast_condition_number"] = max(conds)

    for target in ("population_marginal", "typical_person"):
        Q = model.observation_variance(target)
        block = coefficient_block(B, model, var, cov, Q, design["ntrials"], design["nocc"])
        block["observation_variance"] = Q
        block["residual_variance"] = [var[e]["POT"] + Q[e] for e in range(2)]
        # Residual contrast per single observation: E_1 + E_2 - 2 C_POT, and its root.
        block["residual_contrast_variance"] = contrast["POT"] + Q[0] + Q[1]
        block["residual_contrast_sd"] = B.sqrt(contrast["POT"] + Q[0] + Q[1])
        ref[target] = block
    return ref


def participant_reference(B, params, part):
    """Participant quantities (analysis 16): population mean components at the
    participant's own moderator values, with the participant's observation variance."""
    two = B.exact(2)
    pmodel = Model(B, params, part["z"])
    pvar = [pmodel.components(e, e) for e in range(2)]
    pcov = pmodel.components(0, 1)
    pQ = pmodel.observation_variance("participant", part["scale_effect"])
    counts = participant_counts(B, part["cell_counts"])
    pblock = coefficient_block(B, pmodel, pvar, pcov, pQ, counts, part["nocc_projection"])
    pblock["ntrials"] = counts
    pblock["observation_variance"] = pQ
    pblock["residual_variance"] = [pvar[e]["POT"] + pQ[e] for e in range(2)]
    pblock["residual_contrast_variance"] = (
        pvar[0]["POT"] + pvar[1]["POT"] - two * pcov["POT"] + pQ[0] + pQ[1])
    pblock["residual_contrast_sd"] = B.sqrt(pblock["residual_contrast_variance"])
    return pblock


def summary_participants(case):
    """The three participants of the A2 summary fixture of tests/TestGamma1516Oracle.m:
    the case's participant moved to z = -1; one with zero scale effects and the design
    counts at z = 0; one with the opposite scale effects and fractional medians at z = 1.
    Their D-study number of occasions is the design's."""
    part = case["participant"]
    n1, n2 = case["design"]["ntrials"]
    nocc = case["design"]["nocc"]
    w = part["scale_effect"]
    return [
        {"z": [-1.0], "scale_effect": list(w), "cell_counts": part["cell_counts"], "nocc_projection": nocc},
        {"z": [0.0], "scale_effect": [0.0, 0.0], "cell_counts": [[n1], [n2]], "nocc_projection": nocc},
        {"z": [1.0], "scale_effect": [-w[0], -w[1]], "cell_counts": [[n1, n1 + 3], [n2, n2 + 1]],
         "nocc_projection": nocc},
    ]


def evaluate_case(B, case):
    params = case["params"]
    ref = profile_reference(B, params, case["z"], case["design"])
    ref["participant"] = participant_reference(B, params, case["participant"])
    return ref


def evaluate_summary(B, case):
    """Stored values for the A2 summary comparison of an ill-conditioned one-moderator
    case: the group quantities on the summary's grid z = -1, 0, 1 (the grid point z = 0
    also serves the displayed variance table) and the three fixture participants."""
    grid = [[-1.0], [0.0], [1.0]]
    people = summary_participants(case)
    return {
        "z_grid": [z[0] for z in grid],
        "participants": people,
        "reference": {
            "grid": [profile_reference(B, case["params"], z, case["design"]) for z in grid],
            "participants": [participant_reference(B, case["params"], q) for q in people],
        },
    }


# --------------------------------------------------------------------------------------
# Double-precision mirror of the MATLAB oracle
#
# This is NOT the MATLAB code. It is the same sequence of formulas in Python floats,
# function by function, kept for one purpose: to measure how far a double-precision
# evaluation of those formulas lies from the extended-precision references, so that
# the tolerances of the MATLAB test are justified by a measurement and not by a guess,
# and so that the accuracy of each contrast route is known as a function of its
# condition number.
# --------------------------------------------------------------------------------------
FACETS_OF = {"P": (0,), "O": (1,), "T": (2,), "PO": (0, 1), "PT": (0, 2), "OT": (1, 2), "POT": (0, 1, 2)}
PAIR_BLOCK = {(0, 1): 3, (1, 0): 3, (0, 2): 4, (2, 0): 4, (1, 2): 5, (2, 1): 5}


def mirror_components(alpha, c, m_product):
    """The oracle's hand-derived iterated-difference forms (route 'difference')."""
    a = {A: math.expm1(c[A]) for A in BLOCKS}
    E = {A: math.exp(c[A]) for A in BLOCKS}
    K = {}
    K["P"], K["O"], K["T"] = a["P"], a["O"], a["T"]
    K["PO"] = a["O"] * math.expm1(c["P"] + c["PO"]) + E["P"] * a["PO"]
    K["PT"] = a["T"] * math.expm1(c["P"] + c["PT"]) + E["P"] * a["PT"]
    K["OT"] = a["T"] * math.expm1(c["O"] + c["OT"]) + E["O"] * a["OT"]
    dP = math.expm1(c["P"] + c["PO"] + c["PT"])
    K["POT"] = (a["T"] * (math.expm1(c["O"] + c["OT"]) * dP + E["P"] * E["PT"] * a["PO"])
                + E["O"] * a["OT"] * dP
                + a["O"] * math.exp(c["P"] + c["PO"]) * a["PT"]
                + E["P"] * a["PT"] * a["PO"])
    return {s: m_product * K[s] for s in COMPONENTS}


def additive(constant, weights):
    """An additive set function f(S) = constant + sum of the weights of the blocks inside S,
    stored as (constant, three main weights, 3 x 3 symmetric pair weights)."""
    mains = [weights[0], weights[1], weights[2]]
    pairs = [[0.0] * 3 for _ in range(3)]
    for (x, y), k in PAIR_BLOCK.items():
        pairs[x][y] = weights[k]
    return (constant, mains, pairs)


def additive_delta(f, x):
    """f(S with x) - f(S): the main weight of x plus the pair weights with facets in S."""
    _, mains, pairs = f
    return (mains[x], [pairs[x][y] if y != x else 0.0 for y in range(3)], [[0.0] * 3 for _ in range(3)])


def additive_shift(f, x):
    """f evaluated with facet x added."""
    constant, mains, pairs = f
    return (constant + mains[x], [mains[y] + (pairs[x][y] if y != x else 0.0) for y in range(3)], pairs)


def additive_is_zero(f):
    constant, mains, pairs = f
    return constant == 0 and all(v == 0 for v in mains) and all(v == 0 for row in pairs for v in row)


def iterated_difference(atoms, facets):
    """Iterated first difference, over the listed facets, of a product of atoms
    exp(f) or expm1(f) with additive f, evaluated at the empty set, by the three rules
    of the oracle (difference of exp, difference of expm1, product rule). Returns the
    value and the sum of the magnitudes of the products that were added."""
    if not facets:
        value = 1.0
        for kind, f in atoms:
            value *= math.exp(f[0]) if kind == "exp" else math.expm1(f[0])
        return value, abs(value)
    x, rest = facets[0], facets[1:]
    total = 0.0
    magnitude = 0.0
    for i, (kind, f) in enumerate(atoms):
        df = additive_delta(f, x)
        if additive_is_zero(df):
            continue
        changed = (list(atoms[:i]) + [("exp", f), ("expm1", df)]
                   + [(k, additive_shift(g, x)) for (k, g) in atoms[i + 1:]])
        value, mag = iterated_difference(changed, rest)
        total += value
        magnitude += mag
    return total, magnitude


def mirror_calculus_components(c, m_product):
    """Route 'calculus': the same components from the generic rules."""
    f = additive(0.0, [c[A] for A in BLOCKS])
    return {s: m_product * iterated_difference([("exp", f)], FACETS_OF[s])[0] for s in COMPONENTS}


def mirror_stable_contrast(dalpha, alpha2, sd, rho):
    """The oracle's second contrast route (see localPairedContrast in the MATLAB file).

    G(S) = m_2^2 exp(a_2(S)) * [ expm1(lambda(S))^2 - 2 exp(lambda(S)) expm1(-D(S)/2) ]
    with lambda(S) = log(u_1(S)/u_2(S)) and D(S) the variance of the log-scale
    difference effects inside S; the contrast component on S is the iterated difference
    of G. Every input is formed from differences of the two events first.
    """
    v2 = [sd[k][1] ** 2 for k in range(6)]
    dv = [(sd[k][0] - sd[k][1]) * (sd[k][0] + sd[k][1]) for k in range(6)]
    d = [(sd[k][0] - sd[k][1]) ** 2 + 2 * sd[k][0] * sd[k][1] * (1 - rho[k]) for k in range(6)]
    lam0 = dalpha + 0.5 * sum(dv)
    m2sq = math.exp(2 * alpha2 + sum(v2))
    a2 = additive(0.0, v2)
    lam = additive(lam0, [0.5 * x for x in dv])
    a2lam = additive(lam0, [v2[k] + 0.5 * dv[k] for k in range(6)])
    minus_half_d = additive(0.0, [-0.5 * x for x in d])
    values, conds = {}, {}
    for s in COMPONENTS:
        t1, m1 = iterated_difference([("exp", a2), ("expm1", lam), ("expm1", lam)], FACETS_OF[s])
        t2, m2 = iterated_difference([("exp", a2lam), ("expm1", minus_half_d)], FACETS_OF[s])
        value = m2sq * (t1 - 2 * t2)
        magnitude = m2sq * (m1 + 2 * m2)
        values[s] = value
        conds[s] = magnitude / abs(value) if value != 0 else (1.0 if magnitude == 0 else float("inf"))
    return values, conds


def mirror_oracle(params, z, Q, counts, nocc):
    """Everything the MATLAB oracle computes for one profile, in Python floats."""
    terms = moderator_terms(z)
    alpha = [params["b"][e] + sum(params["b_dim"][2 * k + e] * t for k, t in enumerate(terms))
             for e in range(2)]
    # alpha_1 - alpha_2 from the differences of the coefficients, not of the sums.
    dalpha = (params["b"][0] - params["b"][1]) + sum(
        (params["b_dim"][2 * k] - params["b_dim"][2 * k + 1]) * t for k, t in enumerate(terms))
    sd = [params["sd_id"][0:2], params["sd_occ"], params["sd_trl"],
          params["sd_oid"], params["sd_tid"], params["sd_to"]]
    rho = [params["cor_id"][0][1], params["cor_o"], params["cor_t"],
           params["cor_po"], params["cor_pt"], params["cor_ot"]]
    cee = [{A: sd[i][e] ** 2 for i, A in enumerate(BLOCKS)} for e in range(2)]
    c12 = {A: rho[i] * sd[i][0] * sd[i][1] for i, A in enumerate(BLOCKS)}
    m = [math.exp(alpha[e] + 0.5 * sum(cee[e].values())) for e in range(2)]
    var = [mirror_components(alpha[e], cee[e], m[e] * m[e]) for e in range(2)]
    cov = mirror_components(None, c12, m[0] * m[1])
    calculus = [mirror_calculus_components(cee[e], m[e] * m[e]) for e in range(2)]
    plain, plain_cond = {}, {}
    for s in COMPONENTS:
        plain[s] = var[0][s] + var[1][s] - 2 * cov[s]
        size = var[0][s] + var[1][s] + 2 * abs(cov[s])
        plain_cond[s] = size / abs(plain[s]) if plain[s] != 0 else (1.0 if size == 0 else float("inf"))
    paired, paired_cond = mirror_stable_contrast(dalpha, alpha[1], sd, rho)
    chosen, chosen_cond, route = {}, {}, {}
    for s in COMPONENTS:
        if paired_cond[s] < plain_cond[s]:
            chosen[s], chosen_cond[s], route[s] = paired[s], paired_cond[s], "paired"
        else:
            chosen[s], chosen_cond[s], route[s] = plain[s], plain_cond[s], "plain"
    # Projection (section 5), regrouped around the contrast: with h = 1/max(n1, n2),
    # A/n1 + B/n2 - 2hC = h (A + B - 2C) + A (1/n1 - h) + B (1/n2 - h).
    n1, n2 = counts
    nmax = max(n1, n2)
    h = 1.0 / nmax
    w1 = (nmax - n1) / (n1 * nmax)
    w2 = (nmax - n2) / (n2 * nmax)

    def trial(name):
        return h * chosen[name] + var[0][name] * w1 + var[1][name] * w2

    D = {
        "P": chosen["P"], "O": chosen["O"] / nocc, "PO": chosen["PO"] / nocc,
        "T": trial("T"), "PT": trial("PT"), "OT": trial("OT") / nocc,
        "E": (trial("POT") + Q[0] / n1 + Q[1] / n2) / nocc,
    }
    alloc = {
        "CE": (D["P"] + D["PO"], D["PT"] + D["E"], D["T"] + D["OT"]),
        "CS": (D["P"] + D["PT"], D["PO"] + D["E"], D["O"] + D["OT"]),
        "CES": (D["P"], D["PT"] + D["PO"] + D["E"], D["T"] + D["O"] + D["OT"]),
    }
    return {"var": var, "cov": cov, "calculus": calculus, "plain": plain, "plain_cond": plain_cond,
            "paired": paired, "paired_cond": paired_cond, "chosen": chosen, "chosen_cond": chosen_cond,
            "route": route, "alloc": alloc}


def relative_deviation(got, exact_text):
    exact = float(exact_text)
    if exact == 0:
        return 0.0 if got == 0 else float("inf")
    return abs(got / exact - 1)


def mirror_error(B, case, ref):
    """Deviations of the double mirror from the references for one case."""
    params = case["params"]
    terms = moderator_terms(case["z"])
    ell = [params["b_sigma"][e] + sum(params["b_sigma_dim"][2 * k + e] * t for k, t in enumerate(terms))
           for e in range(2)]
    Q = [math.exp(2 * ell[e] + 2 * params["sd_id"][2 + e] ** 2) for e in range(2)]
    o = mirror_oracle(params, case["z"], Q, case["design"]["ntrials"], case["design"]["nocc"])
    out = {"event": 0.0, "covariance": 0.0, "calculus_vs_difference": 0.0,
           "plain_contrast": 0.0, "plain_contrast_over_condition": 0.0,
           "paired_contrast": 0.0, "chosen_contrast": 0.0, "chosen_condition": 1.0,
           "coefficients": 0.0, "routes": "".join("p" if o["route"][s] == "paired" else "-" for s in COMPONENTS)}
    for i, s in enumerate(COMPONENTS):
        for e in range(2):
            out["event"] = max(out["event"], relative_deviation(o["var"][e][s], ref["event_variance"][e][i]))
            if o["var"][e][s] != 0:
                out["calculus_vs_difference"] = max(
                    out["calculus_vs_difference"], abs(o["calculus"][e][s] / o["var"][e][s] - 1))
        out["covariance"] = max(out["covariance"], relative_deviation(o["cov"][s], ref["covariance"][i]))
        cond = float(ref["contrast_condition_numbers"][i])
        dev = relative_deviation(o["plain"][s], ref["contrast_variance"][i])
        out["plain_contrast"] = max(out["plain_contrast"], dev)
        out["plain_contrast_over_condition"] = max(out["plain_contrast_over_condition"], dev / cond)
        out["paired_contrast"] = max(out["paired_contrast"], relative_deviation(o["paired"][s], ref["contrast_variance"][i]))
        out["chosen_contrast"] = max(out["chosen_contrast"], relative_deviation(o["chosen"][s], ref["contrast_variance"][i]))
        out["chosen_condition"] = max(out["chosen_condition"], o["chosen_cond"][s])
    for kind, (u, r, x) in o["alloc"].items():
        block = ref["population_marginal"][kind]
        pairs = [(u, "universe"), (r, "relative_error"), (r + x, "absolute_error")]
        if u + r > 0:
            pairs += [(u / (u + r), "G"), (u / (u + r + x), "D")]
        for got, key in pairs:
            out["coefficients"] = max(out["coefficients"], relative_deviation(got, block[key]))
    return out


# --------------------------------------------------------------------------------------
# The fixed list of parameter sets
# --------------------------------------------------------------------------------------
def correlation_4x4(rng, strength):
    """A valid 4 x 4 correlation matrix, rounded to four decimals, positive definite.

    Built as the correlation matrix of L L' for a random lower-triangular L. Only the
    entry (1, 2), the cross-event person-mean correlation, enters a reported quantity;
    the other entries are carried so that the same sets can be passed to the production
    calculators, which expect a full matrix.
    """
    while True:
        L = [[0.0] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(i):
                L[i][j] = strength * rng.uniform(-1, 1)
            L[i][i] = 1.0
        S = [[sum(L[i][k] * L[j][k] for k in range(4)) for j in range(4)] for i in range(4)]
        R = [[round(S[i][j] / math.sqrt(S[i][i] * S[j][j]), 4) for j in range(4)] for i in range(4)]
        for i in range(4):
            R[i][i] = 1.0
            for j in range(i):
                R[i][j] = R[j][i]
        if positive_definite(R):
            return R


def positive_definite(R):
    n = len(R)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = R[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                if s <= 1e-6:
                    return False
                L[i][j] = math.sqrt(s)
            else:
                L[i][j] = s / L[j][j]
    return True


def half_t3(rng, scale):
    """|Student t with 3 degrees of freedom| times scale (the core of the SD priors)."""
    z = rng.gauss(0, 1)
    chi2 = sum(rng.gauss(0, 1) ** 2 for _ in range(3))
    return abs(z / math.sqrt(chi2 / 3.0)) * scale


def r4(x):
    return round(x, 4)


def prior_draw(rng, scales, ndim, tail=1.0):
    """One parameter set drawn from priors of the stated scales (R4 section 5).

    Cores: half-t(3) for twelve SDs, half-normal(0.15) for the two occasion SDs, each
    thinned by the quartic factor exp(-(sd / tail)^4) of derivation section 7 through
    rejection. Correlations are uniform draws (LKJ(1) for a 2 x 2 block). Intercepts
    are normal around fixed centers. Values are rounded to four decimals. The purpose
    is coverage of the realistic range of each parameter, not an exact prior sample.
    """
    def sd_pair(scale, core="t"):
        out = []
        for _ in range(2):
            while True:
                s = half_t3(rng, scale) if core == "t" else abs(rng.gauss(0, scale))
                if rng.random() < math.exp(-((s / tail) ** 4)):
                    break
            out.append(max(r4(s), 0.0005))
        return out

    kdim = 2 if ndim == 1 else 6
    centers_mu = [math.log(8.0), math.log(6.0)]
    centers_sigma = [math.log(1.8), math.log(1.4)]
    p = {
        "b": [r4(centers_mu[e] + rng.gauss(0, scales["intercept"])) for e in range(2)],
        "b_dim": [r4(rng.gauss(0, scales["slope_mu"])) for _ in range(kdim)],
        "b_sigma": [r4(centers_sigma[e] + rng.gauss(0, scales["intercept"])) for e in range(2)],
        "b_sigma_dim": [r4(rng.gauss(0, scales["slope_sigma"])) for _ in range(kdim)],
        "sd_id": sd_pair(scales["person_mu"]) + sd_pair(scales["person_sigma"]),
        "cor_id": correlation_4x4(rng, 0.9),
        "sd_occ": sd_pair(0.15, core="normal"),
        "sd_trl": sd_pair(scales["facet"]),
        "sd_oid": sd_pair(scales["facet"]),
        "sd_tid": sd_pair(scales["facet"]),
        "sd_to": sd_pair(scales["ot"]),
    }
    for name in ("cor_o", "cor_t", "cor_po", "cor_pt", "cor_ot"):
        p[name] = r4(rng.uniform(-0.95, 0.95))
    return p


REALISTIC = {"intercept": 0.25, "slope_mu": 0.25, "slope_sigma": 0.125,
             "person_mu": 0.25, "person_sigma": 0.3, "facet": 0.15, "ot": 0.10}
SHIPPED = {"intercept": 0.5, "slope_mu": 0.5, "slope_sigma": 0.25,
           "person_mu": 0.35, "person_sigma": 0.5, "facet": 0.35, "ot": 0.35}


def identity_cor(rho_p):
    R = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    R[0][1] = R[1][0] = rho_p
    return R


def build_cases():
    """The fixed list of cases. Order and content must not change silently: the MATLAB
    test addresses cases by name."""
    cases = []
    rng = random.Random(20261119)

    def add(name, params, z, ntrials, nocc, part_z, scale_effect, cell_counts, nocc_projection, note):
        cases.append({
            "name": name, "note": note, "ndim": len(z), "params": params, "z": z,
            "design": {"ntrials": ntrials, "nocc": nocc},
            "participant": {"z": part_z, "scale_effect": scale_effect,
                            "cell_counts": cell_counts, "nocc_projection": nocc_projection},
        })

    # 1. Medians of the realistic-region priors (R4 section 5; check A3 uses this set).
    #    Median of |t_3| is 0.7649, of |N(0,1)| 0.6745; correlations and slopes 0.
    t, n = 0.7649, 0.6745
    med = {
        "b": [r4(math.log(8.0)), r4(math.log(6.0))], "b_dim": [0.0, 0.0],
        "b_sigma": [r4(math.log(1.8)), r4(math.log(1.4))], "b_sigma_dim": [0.0, 0.0],
        "sd_id": [r4(0.25 * t), r4(0.25 * t), r4(0.3 * t), r4(0.3 * t)],
        "cor_id": identity_cor(0.0),
        "sd_occ": [r4(0.15 * n)] * 2, "sd_trl": [r4(0.15 * t)] * 2,
        "sd_oid": [r4(0.15 * t)] * 2, "sd_tid": [r4(0.15 * t)] * 2, "sd_to": [r4(0.10 * t)] * 2,
        "cor_o": 0.0, "cor_t": 0.0, "cor_po": 0.0, "cor_pt": 0.0, "cor_ot": 0.0,
    }
    add("realistic_prior_medians", med, [0.0], [50, 50], 1, [0.4], [0.2, -0.1],
        [[48, 50, 53], [50, 44, 51]], 1, "medians of the realistic-region priors, reference profile")

    # 2. A hand-specified set with distinct magnitudes in every block, so that an
    #    exchange of two facets changes every number; one moderator at a nonzero value.
    distinct = {
        "b": [2.0794, 1.7918], "b_dim": [0.18, -0.10],
        "b_sigma": [0.5878, 0.3365], "b_sigma_dim": [-0.12, 0.16],
        "sd_id": [0.18, 0.24, 0.22, 0.30],
        "cor_id": [[1.0, 0.35, -0.20, 0.10], [0.35, 1.0, 0.05, -0.15],
                   [-0.20, 0.05, 1.0, 0.25], [0.10, -0.15, 0.25, 1.0]],
        "sd_occ": [0.10, 0.14], "sd_trl": [0.16, 0.12], "sd_oid": [0.12, 0.18],
        "sd_tid": [0.21, 0.15], "sd_to": [0.07, 0.10],
        "cor_o": -0.25, "cor_t": 0.30, "cor_po": 0.40, "cor_pt": -0.20, "cor_ot": 0.35,
    }
    add("distinct_blocks_one_moderator", distinct, [0.7], [18, 14], 3, [-1.1], [0.15, -0.25],
        [[4, 6, 11], [5, 9, 16]], 2, "distinct block magnitudes; unequal counts; three occasions")

    # 3. The same structure with two moderators and their product.
    two_mod = dict(distinct)
    two_mod["b_dim"] = [0.18, -0.10, 0.07, 0.09, 0.04, -0.03]
    two_mod["b_sigma_dim"] = [-0.12, 0.16, 0.06, -0.05, -0.02, 0.04]
    add("distinct_blocks_two_moderators", two_mod, [0.8, -0.6], [7, 12], 2, [1.3, 0.5], [-0.3, 0.2],
        [[9, 12], [15, 20]], 1, "two moderators and their product; fractional participant medians")

    # 4 to 17. Draws at the realistic-region scales, alternating one and two moderators.
    designs = [([50, 50], 1), ([50, 50], 2), ([25, 150], 1), ([60, 110], 2), ([12, 9], 3),
               ([5, 8], 2), ([30, 30], 3), ([75, 100], 1), ([8, 8], 1), ([40, 170], 2),
               ([3, 7], 3), ([20, 35], 1), ([64, 64], 2), ([10, 25], 3)]
    for k, (ntrials, nocc) in enumerate(designs):
        ndim = 1 + (k % 2)
        params = prior_draw(rng, REALISTIC, ndim)
        z = [r4(rng.uniform(-1.8, 1.8)) for _ in range(ndim)]
        pz = [r4(rng.uniform(-1.8, 1.8)) for _ in range(ndim)]
        w = [r4(rng.gauss(0, params["sd_id"][2])), r4(rng.gauss(0, params["sd_id"][3]))]
        occasions = 2 + (k % 3)                       # 2, 3 or 4 occasions attended
        cells = [[max(1, int(round(ntrials[e] * rng.uniform(0.6, 1.2)))) for _ in range(occasions)]
                 for e in range(2)]
        if k % 4 == 3:                                 # one occasion not attended
            cells = [c + [0] for c in cells]
        add("realistic_draw_{:02d}".format(k + 1), params, z, ntrials, nocc, pz, w, cells,
            1 + (k % 2), "draw at the realistic-region prior scales")

    # 18 to 21. Draws at the shipped prior scales: larger SDs, stronger nonlinearity.
    for k, (ntrials, nocc) in enumerate([([50, 50], 1), ([14, 22], 2), ([6, 6], 3), ([90, 30], 1)]):
        ndim = 1 + (k % 2)
        params = prior_draw(rng, SHIPPED, ndim)
        z = [r4(rng.uniform(-1.5, 1.5)) for _ in range(ndim)]
        pz = [r4(rng.uniform(-1.5, 1.5)) for _ in range(ndim)]
        w = [r4(rng.gauss(0, params["sd_id"][2])), r4(rng.gauss(0, params["sd_id"][3]))]
        cells = [[max(1, int(round(ntrials[e] * rng.uniform(0.6, 1.2)))) for _ in range(3)]
                 for e in range(2)]
        add("shipped_draw_{:02d}".format(k + 1), params, z, ntrials, nocc, pz, w, cells, 1,
            "draw at the shipped prior scales")

    # 22. Nearly coincident events: correlations close to one and almost equal SDs, so
    #     that every contrast is a small difference of large terms.
    close = {
        "b": [1.5, 1.52], "b_dim": [0.1, 0.1], "b_sigma": [0.2, 0.25], "b_sigma_dim": [0.05, 0.02],
        "sd_id": [0.30, 0.31, 0.25, 0.25], "cor_id": identity_cor(0.98),
        "sd_occ": [0.12, 0.12], "sd_trl": [0.20, 0.21], "sd_oid": [0.15, 0.14],
        "sd_tid": [0.18, 0.18], "sd_to": [0.09, 0.10],
        "cor_o": 0.97, "cor_t": 0.99, "cor_po": 0.95, "cor_pt": 0.98, "cor_ot": 0.96,
    }
    add("nearly_coincident_events", close, [0.5], [20, 24], 2, [0.0], [0.0, 0.0],
        [[20, 22, 19], [24, 25, 21]], 2, "ill-conditioned contrasts")

    # 23. Negative correlations in every block.
    negative = dict(distinct)
    negative["cor_id"] = identity_cor(-0.6)
    negative.update({"cor_o": -0.9, "cor_t": -0.5, "cor_po": -0.7, "cor_pt": -0.3, "cor_ot": -0.8})
    add("negative_correlations", negative, [-1.2], [9, 30], 2, [0.9], [0.3, 0.3],
        [[9, 10, 8, 12], [30, 28, 31, 25]], 3, "negative cross-event correlations")

    # 24. Small variances on the log scale and almost no scale heterogeneity.
    small = dict(distinct)
    small.update({"sd_id": [0.02, 0.03, 0.001, 0.002], "sd_occ": [0.01, 0.015],
                  "sd_trl": [0.02, 0.01], "sd_oid": [0.015, 0.02], "sd_tid": [0.025, 0.02],
                  "sd_to": [0.01, 0.012]})
    add("small_log_scale_variances", small, [0.3], [10, 10], 2, [0.3], [0.001, -0.001],
        [[10, 10, 10], [10, 10, 10]], 2, "near-Gaussian regime")

    # 25. Exact zeros: no trial-by-occasion and no person-by-occasion variance, and
    #     independent occasion effects across events.
    zeros = dict(distinct)
    zeros.update({"sd_to": [0.0, 0.0], "sd_oid": [0.0, 0.0], "cor_o": 0.0})
    add("zero_two_way_blocks", zeros, [0.2], [6, 10], 2, [-0.4], [0.1, 0.0],
        [[6, 7, 5], [10, 12, 9]], 1, "exact zeros in two blocks")

    # 26. Large SDs near the upper part of the shipped priors' bulk.
    large = dict(distinct)
    large.update({"sd_id": [0.7, 0.9, 0.8, 0.6], "sd_occ": [0.3, 0.35], "sd_trl": [0.6, 0.5],
                  "sd_oid": [0.5, 0.45], "sd_tid": [0.65, 0.7], "sd_to": [0.4, 0.5]})
    add("large_sds", large, [1.0], [15, 15], 2, [-0.5], [0.5, -0.4],
        [[15, 12, 18], [15, 17, 11]], 2, "strong nonlinearity")

    # 27 to 29. Events that coincide up to eps: every cross-event correlation is
    # 1 - eps, and the intercepts, one slope, and three SD pairs differ by sqrt(eps)
    # (absolutely for the intercepts and the slope, relatively for the SDs), so that
    # the correlation deficit and the mean and SD differences contribute to the
    # contrasts at the same order. The intercepts grow as log(1/eps)/2 so that the
    # contrasts stay of order 1 to 10 while each event's components grow as 1/eps:
    # the plain expression K1 + K2 - 2C then has a condition number of about 1/eps,
    # and the contrasts are large enough for the relative tolerance of check A2 to
    # apply (below 1e-4 that check switches to an absolute tolerance).
    base = [0.30, 0.12, 0.20, 0.15, 0.18, 0.09]
    for label, eps in (("1e6", 1e-6), ("1e9", 1e-9), ("1e12", 1e-12)):
        root = math.sqrt(eps)
        b1 = 0.5 * math.log(1.0 / eps) + 1.0
        rho = 1.0 - eps
        near = {
            "b": [b1, b1 + root], "b_dim": [0.1, 0.1 + root],
            "b_sigma": [0.2, 0.25], "b_sigma_dim": [0.05, 0.02],
            "sd_id": [base[0], base[0] * (1 + root), 0.25, 0.25], "cor_id": identity_cor(rho),
            "sd_occ": [base[1], base[1]], "sd_trl": [base[2], base[2] * (1 - root)],
            "sd_oid": [base[3], base[3]], "sd_tid": [base[4], base[4] * (1 + 2 * root)],
            "sd_to": [base[5], base[5]],
            "cor_o": rho, "cor_t": rho, "cor_po": rho, "cor_pt": rho, "cor_ot": rho,
        }
        # Equal trial counts: with unequal counts the unshared trial levels of the longer
        # event contribute its own (huge) trial-indexed variance to the error, the
        # coefficients collapse to about eps, and nothing would depend on the contrasts.
        add("coincident_rho_1m" + label, near, [0.5], [20, 20], 2, [0.3], [0.1, -0.2],
            [[20, 22, 19], [20, 21, 18]], 2,
            "all cross-event correlations 1 - {:g}; near-coincident means and SDs".format(eps))

    # 30. Exactly coincident events: every correlation exactly 1, equal intercepts,
    # slopes, and SDs. Every person-indexed contrast is exactly zero; the difference
    # score still carries trial-indexed variance because the trial counts differ.
    same = {
        "b": [2.0, 2.0], "b_dim": [0.1, 0.1], "b_sigma": [0.2, 0.25], "b_sigma_dim": [0.05, 0.02],
        "sd_id": [base[0], base[0], 0.25, 0.25], "cor_id": identity_cor(1.0),
        "sd_occ": [base[1], base[1]], "sd_trl": [base[2], base[2]], "sd_oid": [base[3], base[3]],
        "sd_tid": [base[4], base[4]], "sd_to": [base[5], base[5]],
        "cor_o": 1.0, "cor_t": 1.0, "cor_po": 1.0, "cor_pt": 1.0, "cor_ot": 1.0,
    }
    add("exactly_coincident_events", same, [0.5], [20, 24], 2, [0.3], [0.1, -0.2],
        [[20, 22, 19], [24, 25, 21]], 2, "all cross-event correlations exactly 1; equal events")

    # 31 to 34 (appended after the second review, 2026-11-19). The near-coincident
    # regime of case 28 (all correlations 1 - 1e-9) combined with one other feature
    # each, so that the ill-conditioned contrasts are also reached with a log-scale SD
    # above 1, with unequal trial counts, with one well-conditioned block beside the
    # ill-conditioned ones, and with an exact zero.
    def near(eps):
        root = math.sqrt(eps)
        b1 = 0.5 * math.log(1.0 / eps) + 1.0
        rho = 1.0 - eps
        return {
            "b": [b1, b1 + root], "b_dim": [0.1, 0.1 + root],
            "b_sigma": [0.2, 0.25], "b_sigma_dim": [0.05, 0.02],
            "sd_id": [base[0], base[0] * (1 + root), 0.25, 0.25], "cor_id": identity_cor(rho),
            "sd_occ": [base[1], base[1]], "sd_trl": [base[2], base[2] * (1 - root)],
            "sd_oid": [base[3], base[3]], "sd_tid": [base[4], base[4] * (1 + 2 * root)],
            "sd_to": [base[5], base[5]],
            "cor_o": rho, "cor_t": rho, "cor_po": rho, "cor_pt": rho, "cor_ot": rho,
        }, root

    whole = [[20, 22, 19], [20, 21, 18]]

    # 31. A log-scale SD above 1 (person by trial, 1.1), where expm1 is far from linear.
    large_sd, root = near(1e-9)
    large_sd["sd_tid"] = [1.1, 1.1 * (1 + 2 * root)]
    add("coincident_sd_above_one", large_sd, [0.5], [20, 20], 2, [0.3], [0.1, -0.2], whole, 2,
        "correlations 1 - 1e-9; one log-scale SD of 1.1")

    # 32. Unequal trial counts. The four trial levels that only the longer event has
    # carry that event's own trial-indexed variance, which is about 1/eps times the
    # contrasts, so the projected error is dominated by it and G and D are of the order
    # of eps; the single-observation ICCs (one trial each) are not affected.
    unequal, root = near(1e-9)
    add("coincident_unequal_counts", unequal, [0.5], [20, 24], 2, [0.3], [0.1, -0.2],
        [[20, 22, 19], [24, 25, 21]], 2, "correlations 1 - 1e-9; unequal trial counts")

    # 33. Mixed conditioning: the occasion-by-trial block has a cross-event correlation
    # of 0.3 and SDs small enough (4e-5 and 5e-5) that its well-conditioned contrast is
    # of the same order as the ill-conditioned ones.
    mixed, root = near(1e-9)
    mixed["sd_to"] = [4e-5, 5e-5]
    mixed["cor_ot"] = 0.3
    add("coincident_mixed_correlations", mixed, [0.5], [20, 20], 2, [0.3], [0.1, -0.2], whole, 2,
        "correlations 1 - 1e-9 except occasion by trial at 0.3")

    # 34. One block with an SD of exactly zero (person by occasion).
    zero_block, root = near(1e-9)
    zero_block["sd_oid"] = [0.0, 0.0]
    add("coincident_zero_sd_block", zero_block, [0.5], [20, 20], 2, [0.3], [0.1, -0.2], whole, 2,
        "correlations 1 - 1e-9; person-by-occasion SD exactly zero")
    return cases


# --------------------------------------------------------------------------------------
# Serialization
# --------------------------------------------------------------------------------------
def to_text(B, obj):
    """Replace every extended-precision number by its STORED_DIGITS-digit string."""
    if isinstance(obj, dict):
        return {k: to_text(B, v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_text(B, v) for v in obj]
    if obj is None or isinstance(obj, (str, float, int)):
        return obj
    return B.text(obj, STORED_DIGITS)


def build_document(B):
    cases = build_cases()
    out_cases = []
    worst = {"event": 0.0, "covariance": 0.0, "calculus_vs_difference": 0.0,
             "plain_contrast_over_condition": 0.0, "chosen_contrast": 0.0,
             "chosen_condition": 1.0, "coefficients": 0.0}
    ill, formula_only = [], []
    for case in cases:
        ref = to_text(B, evaluate_case(B, case))
        entry = dict(case)
        entry["reference"] = ref
        entry["ill_conditioned"] = float(ref["contrast_condition_number"]) > ILL_CONDITIONED_ABOVE
        # Every case carries the key "summary" (null unless stored values exist), so that
        # the list of cases decodes to one uniform structure array in MATLAB.
        entry["summary"] = None
        if entry["ill_conditioned"]:
            ill.append(case["name"])
            if case["ndim"] == 1:
                entry["summary"] = to_text(B, evaluate_summary(B, case))
        if not ref["participant"]["enumerated"]:
            formula_only.append(case["name"])
        err = mirror_error(B, case, ref)
        entry["double_mirror"] = err
        for k in worst:
            worst[k] = max(worst[k], err[k])
        out_cases.append(entry)
    return {
        "meta": {
            "description": "Extended-precision references for PsyRATGamma1516Oracle",
            "generator": "tests/fixtures/gamma1516_oracle/generate_gamma1516_oracle_reference.py",
            "specification": "documentation/gamma_dynamic_twofacet_derivation.md, sections 1 to 5",
            "backend": B.name,
            "working_digits": WORKING_DIGITS,
            "stored_significant_digits": STORED_DIGITS,
            "internal_route_agreement_digits": AGREE_DIGITS,
            "number_of_cases": len(out_cases),
            "component_order": list(COMPONENTS),
            "kinds": {"CE": "consistency (occasions fixed, trials random)",
                      "CS": "stability (trials fixed, occasions random)",
                      "CES": "combined (trials and occasions random)"},
            "ill_conditioned_rule": (
                "largest condition number of K1 + K2 - 2C over the seven components above {:g}"
                .format(ILL_CONDITIONED_ABOVE)),
            "ill_conditioned_cases": ill,
            "participant_formula_only_cases": formula_only,
            "participant_formula_only_note": (
                "The participant's median trial count is fractional, so no finite measurement "
                "procedure exists to enumerate. These participant blocks check arithmetic "
                "against the same section 5 formulas, not against the definition."),
            "double_mirror_worst": worst,
            "double_mirror_note": (
                "Python-float evaluation of the oracle's formulas against these references, "
                "largest relative deviation over the cases. chosen_contrast is the route the "
                "oracle selects per component (the smaller reported condition number); "
                "plain_contrast_over_condition is the deviation of K1 + K2 - 2C divided by its "
                "stored condition number. Not a MATLAB measurement."),
        },
        "cases": out_cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true",
                        help="recompute and compare with the stored file; write nothing")
    parser.add_argument("--compare-backends", action="store_true",
                        help="require mpmath and decimal to agree to the stored digits")
    parser.add_argument("--backend", choices=("auto", "mpmath", "decimal"), default="auto")
    args = parser.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    target = os.path.join(here, "gamma1516_oracle_reference.json")

    if args.compare_backends:
        a = build_document(MpmathBackend(WORKING_DIGITS))["cases"]
        b = build_document(DecimalBackend(WORKING_DIGITS))["cases"]
        ja = json.dumps([c["reference"] for c in a], sort_keys=True)
        jb = json.dumps([c["reference"] for c in b], sort_keys=True)
        # The two backends format exponents differently, so compare numerically.
        fa = [float(x) for x in ja.replace('"', " ").replace(",", " ").split() if _is_number(x)]
        fb = [float(x) for x in jb.replace('"', " ").replace(",", " ").split() if _is_number(x)]
        ok = len(fa) == len(fb) and all(x == y for x, y in zip(fa, fb))
        print("backends agree after rounding to double:", ok)
        return 0 if ok else 1

    B = make_backend(args.backend)
    document = build_document(B)
    text = json.dumps(document, indent=1) + "\n"
    if args.check:
        with open(target, "r", encoding="utf-8") as handle:
            stored = json.load(handle)
        same = stored["cases"] == document["cases"]
        print("stored file matches recomputation:", same, "(backend {})".format(B.name))
        return 0 if same else 1
    with open(target, "w", encoding="utf-8") as handle:
        handle.write(text)
    print("wrote {} cases to {} (backend {})".format(len(document["cases"]), target, B.name))
    print("double mirror, largest relative deviation:", document["meta"]["double_mirror_worst"])
    for entry in document["cases"]:
        m = entry["double_mirror"]
        print("  {:32s} cond {:9.3g} plain {:8.1e} paired {:8.1e} chosen {:8.1e} (cond {:6.2f}, routes {}) coef {:8.1e}".format(
            entry["name"], float(entry["reference"]["contrast_condition_number"]), m["plain_contrast"],
            m["paired_contrast"], m["chosen_contrast"], m["chosen_condition"], m["routes"], m["coefficients"]))
    return 0


def _is_number(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


if __name__ == "__main__":
    sys.exit(main())
