#!/usr/bin/env python3
"""Reference values for psyrat_gamma_difftrt_occ_marginal.m (method A).

WHAT THIS COMPUTES
    For a 2-by-2 sufficient statistic S = O'O of NOCC bivariate occasion effects
    and a prior on theta = (s1, s2, rho),

        m(S) = integral  p(theta) * |Sigma(theta)|^(-NOCC/2)
                         * exp(-trace(Sigma(theta)^-1 S) / 2)  d theta,

    with p NORMALIZED (so that the mean importance weight is 1) and with the
    factor (2*pi)^(-NOCC) of the normal density left out (one constant common
    to every draw and prior). For the cases marked "detail" it also computes
    the conditional distribution of theta given S (proportional to the
    integrand): marginal distribution functions of s1, s2 and rho at fixed
    points, E[s1*s2*rho], and two joint probabilities.

HOW, AND WHY IT IS INDEPENDENT OF THE MATLAB FILE
    The integral is evaluated directly from the definition in the coordinates
    (log s1, log s2, atanh rho) by a composite Gauss-Legendre product rule on a
    fixed box. Nothing here uses the rotated coordinates, the "c cosh(u)" form
    of the exponent, the per-cell correlation grid or the trapezoid rules of the
    MATLAB file, and no code is shared. The rule is not adaptive; its accuracy
    is established by recomputation with panels of twice the width and with a
    wider correlation range (see "convergence" in the output), and by the
    separate adaptive computation in crosscheck_reference.R, which uses a
    Bessel-function closed form for the correlation integral.

    A fixed product rule in these coordinates cannot resolve a nearly singular S
    (the integrand then lives on a sheet |s2/s1 - const| < about sqrt(1-rho^2)).
    Cases with 1 - |r| below 5e-3 are therefore NOT computed here; their
    reference comes from crosscheck_reference.R alone and is labeled as such.

USAGE
    python3 generate_reference.py            # writes reference_inputs.json and
                                             # reference_method_a.json
    python3 generate_reference.py --quick    # coarse panels, for a smoke run
    python3 generate_reference.py --inputs-only   # only reference_inputs.json

Requires Python 3 and numpy only. Deterministic: no random numbers.
"""
import json
import math
import os
import sys
import platform
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------
# Numerical settings of the reference rule. Each is checked by the convergence
# record written next to the values.
# ----------------------------------------------------------------------------
GL_ORDER = 10          # Gauss-Legendre points per panel
PANEL = 0.125          # panel width in log s1, log s2 and atanh rho
T_HI = 14.0            # lower limit of s_k is sqrt(S_kk)/T_HI: beyond it the
                       # likelihood factor is below exp(-T_HI^2/4) = exp(-49)
TAIL_HI = 3.0          # upper limit of s_k is TAIL_HI*tail_scale: exp(-81)
HN_HI = 12.0           # ... or HN_HI*scale for a half-normal core: exp(-72)
Z_MAX = 16.0           # |atanh rho| <= Z_MAX
BLOCK = 4              # log-s1 nodes handled per vectorized block


def gauss_legendre(lo, hi, width, order=GL_ORDER):
    """Composite Gauss-Legendre nodes, weights and panel edges on [lo, hi]."""
    npan = max(1, int(math.ceil((hi - lo) / width - 1e-9)))
    xg, wg = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(lo, hi, npan + 1)
    half = 0.5 * np.diff(edges)
    mid = 0.5 * (edges[1:] + edges[:-1])
    x = (mid[:, None] + half[:, None] * xg[None, :]).ravel()
    w = (half[:, None] * wg[None, :]).ravel()
    return x, w, edges


def log_core(s, family, scale):
    """Log of the unnormalized core density of one occasion SD."""
    if family == "halfnormal":
        return -0.5 * (s / scale) ** 2
    if family == "halft3":
        return -2.0 * np.log1p((s / scale) ** 2 / 3.0)
    raise ValueError("unknown family " + str(family))


def log_norm_sd(family, scale, tail):
    """log integral_0^inf core(s) exp(-(s/tail)^4) ds, by Gauss-Legendre on s."""
    hi = 4.0 * tail
    if family == "halfnormal":
        hi = min(hi, 40.0 * scale)
    s, w, _ = gauss_legendre(0.0, hi, hi / 400.0, 12)
    return math.log(float(np.sum(w * np.exp(log_core(s, family, scale) - (s / tail) ** 4))))


def log_norm_lkj(eta):
    """log integral_{-1}^{1} (1-rho^2)^(eta-1) d rho = log B(1/2, eta)."""
    return 0.5 * math.log(math.pi) + math.lgamma(eta) - math.lgamma(eta + 0.5)


def build_S(case):
    """S11, S22, S12 as doubles, and 1 - r^2 exactly from those doubles."""
    S11 = float(case["S11"])
    S22 = float(case["S22"])
    if "one_minus_abs_r" in case:
        r = float(case["r_sign"]) * (1.0 - float(case["one_minus_abs_r"]))
    else:
        r = float(case["r"])
    S12 = r * math.sqrt(S11 * S22)
    omr2 = float(1 - Fraction(S12) ** 2 / (Fraction(S11) * Fraction(S22)))
    return S11, S22, S12, omr2


def reference(case, prior_set, panel=PANEL, z_max=Z_MAX, detail=False):
    """Method A for one case and all cores of its prior set."""
    n = int(case["nocc"])
    eta = float(prior_set["lkj"])
    tail = float(prior_set["tail_scale"])
    cores = prior_set["cores"]
    S11, S22, S12, omr2 = build_S(case)
    a1, a2 = math.sqrt(S11), math.sqrt(S22)
    r = S12 / (a1 * a2)
    absr = abs(r)
    omr = omr2 / (1.0 + absr)                    # 1 - |r| without cancellation
    mexp = n - 2.0 * eta                         # exponent of cosh(z), see below

    # Box. The upper limit covers every core of the set.
    s_hi = 0.0
    for c in cores:
        up = TAIL_HI * tail
        if c["family"] == "halfnormal":
            up = min(up, HN_HI * c["scale"])
        s_hi = max(s_hi, up)
    x1, w1, e1 = gauss_legendre(math.log(a1 / T_HI), math.log(s_hi), panel)
    x2, w2, e2 = gauss_legendre(math.log(a2 / T_HI), math.log(s_hi), panel)
    z, wz, ez = gauss_legendre(-z_max, z_max, panel)
    nzp = len(ez) - 1

    # Correlation part. With rho = tanh(z): d rho = sech(z)^2 dz, so
    # (1-rho^2)^(eta-1-n/2) d rho = cosh(z)^(n-2*eta) dz, and
    # trace(Sigma^-1 S)/2 = cosh(z)^2 * [ (t1-t2)^2 + 2 t1 t2 (1 - rho r) ] / 2
    # with t_k = sqrt(S_kk)/s_k. The factor 1 - rho*r is formed without
    # cancellation: 1 - |rho||r| = (1-|rho|) + |rho|(1-|r|) when rho and r share
    # a sign, 1 + |rho||r| otherwise.
    az = np.abs(z)
    e2z = np.exp(-2.0 * az)
    abs_rho = (1.0 - e2z) / (1.0 + e2z)
    one_minus_abs_rho = 2.0 * e2z / (1.0 + e2z)
    same = (z * r) >= 0.0
    omrr = np.where(same, one_minus_abs_rho + abs_rho * omr, 1.0 + abs_rho * absr)
    logcosh = az + np.log1p(e2z) - math.log(2.0)
    cosh2 = np.exp(2.0 * logcosh)
    rho = np.tanh(z)

    t1 = a1 * np.exp(-x1)
    t2 = a2 * np.exp(-x2)
    off = (1 - n) * math.log(a1 * a2)            # scale of the Jacobian factor

    G0 = np.zeros((len(x1), len(x2)))            # integral over z
    Gr = np.zeros((len(x1), len(x2)))            # integral over z of rho * ...
    Gp = np.zeros((len(x1), len(x2), nzp)) if detail else None   # per z panel
    for b in range(0, len(x1), BLOCK):
        sl = slice(b, min(b + BLOCK, len(x1)))
        T1 = t1[sl, None, None]
        T2 = t2[None, :, None]
        qh = 0.5 * cosh2[None, None, :] * ((T1 - T2) ** 2 + 2.0 * T1 * T2 * omrr[None, None, :])
        # (s1 s2)^(-n) ds1 ds2 = (s1 s2)^(1-n) dx1 dx2, x = log s
        le = (1 - n) * (x1[sl, None, None] + x2[None, :, None]) - off \
            + mexp * logcosh[None, None, :] - qh
        E = np.exp(le) * wz[None, None, :]
        G0[sl] = E.sum(axis=2)
        Gr[sl] = (E * rho[None, None, :]).sum(axis=2)
        if detail:
            Gp[sl] = E.reshape(E.shape[0], E.shape[1], nzp, GL_ORDER).sum(axis=3)

    s1 = np.exp(x1)
    s2 = np.exp(x2)
    lz_lkj = log_norm_lkj(eta)
    out = {"S11": S11, "S22": S22, "S12": S12,
           "one_minus_r2": omr2, "nocc": n, "lkj": eta, "tail_scale": tail,
           "priors": []}
    for c in cores:
        lz = log_norm_sd(c["family"], c["scale"], tail)
        W1 = w1 * np.exp(log_core(s1, c["family"], c["scale"]) - (s1 / tail) ** 4)
        W2 = w2 * np.exp(log_core(s2, c["family"], c["scale"]) - (s2 / tail) ** 4)
        row = G0 @ W2                              # function of s1
        col = W1 @ G0                              # function of s2
        tot = float(W1 @ row)
        rec = {"family": c["family"], "scale": c["scale"],
               "log_norm_sd": lz, "log_norm_lkj": lz_lkj,
               "logm": off + math.log(tot) - 2.0 * lz - lz_lkj}
        if detail:
            order = GL_ORDER
            # distribution functions at panel edges (exact for the rule)
            c1 = np.concatenate([[0.0], np.cumsum((W1 * row).reshape(-1, order).sum(axis=1))]) / tot
            c2 = np.concatenate([[0.0], np.cumsum((W2 * col).reshape(-1, order).sum(axis=1))]) / tot
            pz = np.einsum("i,ijp,j->p", W1, Gp, W2)
            cz = np.concatenate([[0.0], np.cumsum(pz)]) / tot
            targets = [0.05, 0.2, 0.4, 0.6, 0.8, 0.95]
            i1 = sorted(set(int(np.argmin(np.abs(c1 - t))) for t in targets))
            i2 = sorted(set(int(np.argmin(np.abs(c2 - t))) for t in targets))
            iz = sorted(set(int(np.argmin(np.abs(cz - t))) for t in targets))
            rec["s1_points"] = [float(math.exp(e1[i])) for i in i1]
            rec["s1_cdf"] = [float(c1[i]) for i in i1]
            rec["s2_points"] = [float(math.exp(e2[i])) for i in i2]
            rec["s2_cdf"] = [float(c2[i]) for i in i2]
            rec["rho_points"] = [float(math.tanh(ez[i])) for i in iz]
            rec["rho_cdf"] = [float(cz[i]) for i in iz]
            # joint: E[s1 s2 rho]
            rec["mean_s1_s2_rho"] = float((W1 * s1) @ Gr @ (W2 * s2) / tot)
            # joint: P(s1 <= a, s2 <= b) and P(s2 <= b, rho <= c) at the edges
            # nearest to the three medians
            j1 = int(np.argmin(np.abs(c1 - 0.5)))
            j2 = int(np.argmin(np.abs(c2 - 0.5)))
            jz = int(np.argmin(np.abs(cz - 0.5)))
            m1 = np.arange(len(x1)) < j1 * order
            m2 = np.arange(len(x2)) < j2 * order
            rec["cross_a"] = float(math.exp(e1[j1]))
            rec["cross_b"] = float(math.exp(e2[j2]))
            rec["cross_c"] = float(math.tanh(ez[jz]))
            rec["p_s1_le_a_and_s2_le_b"] = float((W1 * m1) @ G0 @ (W2 * m2) / tot)
            Gz = Gp[:, :, :jz].sum(axis=2)
            rec["p_s2_le_b_and_rho_le_c"] = float(W1 @ Gz @ (W2 * m2) / tot)
        out["priors"].append(rec)
    return out


def near_singular(case):
    if "one_minus_abs_r" in case:
        return float(case["one_minus_abs_r"]) < 5e-3
    return 1.0 - abs(float(case["r"])) < 5e-3


def main():
    quick = "--quick" in sys.argv
    with open(os.path.join(HERE, "reference_cases.json")) as f:
        spec = json.load(f)
    panel = 0.5 if quick else PANEL
    # The inputs as every implementation must receive them: three doubles per
    # case, and 1 - r^2 computed exactly (rational arithmetic) from those three
    # doubles. crosscheck_reference.R reads this file.
    inputs = {}
    for case in spec["cases"]:
        S11, S22, S12, omr2 = build_S(case)
        inputs[case["id"]] = {"S11": S11, "S22": S22, "S12": S12, "one_minus_r2": omr2}
    with open(os.path.join(HERE, "reference_inputs.json"), "w") as f:
        json.dump(inputs, f, indent=1)
        f.write("\n")
    if "--inputs-only" in sys.argv:
        print("wrote reference_inputs.json")
        return
    results = {}
    convergence = {}
    for case in spec["cases"]:
        cid = case["id"]
        if near_singular(case):
            print("skip (nearly singular, method B only):", cid, flush=True)
            continue
        ps = spec["prior_sets"][case["prior_set"]]
        res = reference(case, ps, panel=panel, detail=bool(case.get("detail", False)))
        results[cid] = res
        # Convergence record: panels of twice the width, and a wider z range
        # with the original panels. Reported as the largest change in logm.
        coarse = reference(case, ps, panel=2.0 * panel)
        wide = reference(case, ps, panel=panel, z_max=Z_MAX + 6.0)
        d_coarse = max(abs(float(a["logm"]) - float(b["logm"]))
                       for a, b in zip(res["priors"], coarse["priors"]))
        d_wide = max(abs(float(a["logm"]) - float(b["logm"]))
                     for a, b in zip(res["priors"], wide["priors"]))
        convergence[cid] = {"max_abs_dlogm_double_panel_width": d_coarse,
                            "max_abs_dlogm_wider_z_range": d_wide}
        print("%-22s  d(2x panel) %.2e   d(wider z) %.2e" % (cid, d_coarse, d_wide), flush=True)
    doc = {
        "method": "A: composite Gauss-Legendre product rule in (log s1, log s2, atanh rho)",
        "settings": {"gl_order": GL_ORDER, "panel": panel, "t_hi": T_HI, "tail_hi": TAIL_HI,
                     "hn_hi": HN_HI, "z_max": Z_MAX},
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "convergence": convergence,
        "cases": results,
    }
    name = "reference_method_a_quick.json" if quick else "reference_method_a.json"
    with open(os.path.join(HERE, name), "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    print("wrote", name)


if __name__ == "__main__":
    main()
