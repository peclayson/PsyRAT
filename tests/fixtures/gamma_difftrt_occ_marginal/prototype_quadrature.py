#!/usr/bin/env python3
"""Python port of the algorithm in psyrat_gamma_difftrt_occ_marginal.m.

PURPOSE AND STATUS
    The MATLAB file was written without running MATLAB. This port follows it
    step by step (same coordinates, same grids, same formulas, same defaults)
    so that the numerical design could be measured against the independent
    references before the MATLAB tests were ever run. It is design evidence
    only:

      * it is NOT a reference: it shares the whole algorithm with the MATLAB
        file, so agreement between the two shows a faithful port, not a correct
        method;
      * no fixture value read by the MATLAB tests comes from this file, with one
        labeled exception: design_evidence.json records what this port obtained
        on the test inputs, and the tests do not read that file.

    Array layout: draws along axis 0, delta nodes along axis 1, sigma nodes
    along axis 2, correlation (u) nodes along axis 3, as in the MATLAB file.

Requires Python 3 and numpy.
"""
import math

import numpy as np

DEFAULTS = dict(
    n_delta=81, n_sigma=49, n_u=17,
    L_lik=36.0, L_prior=36.0, L_u=30.0,
    ridge_nodes=1.5, ridge_max_fraction=0.6, t0=2.0,
    refine=8, n_rho=257, floor=60.0,
    tol_shell=1e-6, tol_logm=1e-3,
    one_minus_r2_min=1e-14, chunk=32,
)

REASONS = {0: "ok", 1: "nonfinite S", 2: "nonpositive diagonal of S",
           3: "S not positive semidefinite", 4: "S numerically singular",
           5: "nocc below 2", 6: "S outside the range of the grid",
           7: "nonfinite result", 8: "uniforms outside (0,1)",
           9: "fourth column of S inconsistent with the first three"}


def log_core(s, family, scale):
    if family == "halfnormal":
        return -0.5 * (s / scale) ** 2
    if family == "halft3":
        return -2.0 * np.log1p((s / scale) ** 2 / 3.0)
    raise ValueError("unknown family")


def log_norm_sd(family, scale, tail, L_prior):
    """log integral_0^inf core(s) exp(-(s/tail)^4) ds: trapezoid rule in log s."""
    up = tail * (2.0 * L_prior) ** 0.25
    if family == "halfnormal":
        up = min(up, scale * math.sqrt(4.0 * L_prior))
    x = math.log(up) - 40.0 + 40.0 * np.arange(2001) / 2000.0
    s = np.exp(x)
    f = np.exp(log_core(s, family, scale) - (s / tail) ** 4 + x)
    h = 40.0 / 2000.0
    return math.log(h * (np.sum(f) - 0.5 * (f[0] + f[-1])))


def tau_hi(n, L):
    """Solve tau - (n-1) log(tau) = L - (n-1)(log(n-1) - 1) for tau > n-1."""
    k = n - 1.0
    rhs = L - (k * (math.log(k) - 1.0) if k > 0 else 0.0)
    tau = max(k, 1.0) + L
    for _ in range(200):
        tau = rhs + k * math.log(tau)
    return tau


def delta_of_v(v, R1, R2, w, f, b1, b2):
    """Invert v = (1-f)(delta+R1)/(R1+R2) + f(asinh(delta/w)+b1)/(b1+b2)."""
    R = R1 + R2
    bt = b1 + b2
    v0 = (1.0 - f) * R1 / R + f * b1 / bt
    side = v >= v0
    vt = np.where(side, v, 1.0 - v)
    Ra = np.where(side, R1, R2)
    ba = np.where(side, b1, b2)
    bb = np.where(side, b2, b1)
    yL = bt * (vt - (1.0 - f) * Ra / R) / f - ba
    dU = R * (vt - f * ba / bt) / (1.0 - f) - Ra
    yU = np.arcsinh(np.maximum(dU, 0.0) / w)
    y = np.maximum(np.minimum(np.minimum(yL, yU), bb), 0.0)
    nit = 0
    for nit in range(1, 61):
        G = (1.0 - f) * (w * np.sinh(y) + Ra) / R + f * (y + ba) / bt - vt
        dG = (1.0 - f) * w * np.cosh(y) / R + f / bt
        step = G / dG
        y = np.maximum(y - step, 0.0)
        if np.max(np.abs(step)) < 1e-13:
            break
    delta = np.where(side, 1.0, -1.0) * w * np.sinh(y)
    return delta, nit


def u_range(c, mexp, L_u):
    """Half-width U of the u grid: exp(-c (cosh U - 1)) = exp(-L_u), widened
    for a nonzero exponent of cosh(z)."""
    y0 = L_u / c
    U = np.log1p(y0 + np.sqrt(y0 * (y0 + 2.0)))          # acosh(1 + L_u/c)
    if mexp != 0.0:
        y1 = (L_u + abs(mexp) * U) / c
        U = np.log1p(y1 + np.sqrt(y1 * (y1 + 2.0)))
    return U


def inner_integral(c, z0, mexp, n_u, L_u):
    """Scaled correlation integral on a per-cell grid.

    Returns Jhat (fine), Jhat_coarse, end_fraction with
        J = cosh(z0)^m * exp(-c) * Jhat,
        J = (1/2) integral cosh(z0+u/2)^m exp(-c cosh u) du.
    c: array (...,); z0 broadcastable to it. The u grid is appended as the
    last axis.
    """
    U = u_range(c, mexp, L_u)
    hu = U / (n_u - 1)
    k = np.arange(n_u)
    E = np.exp(hu[..., None] * k)                         # exp(u)
    chm1 = (E - 1.0) ** 2 / (2.0 * E)                     # cosh(u) - 1
    arg = -c[..., None] * chm1
    if mexp == 0.0:
        term = np.exp(arg)
    else:
        rE = np.sqrt(E)                                   # exp(u/2)
        p, q = half_stable(z0 * np.ones_like(c))
        p = p[..., None]
        q = q[..., None]
        term = 0.5 * (np.exp(mexp * np.log(p * rE + q / rE) + arg)
                      + np.exp(mexp * np.log(q * rE + p / rE) + arg))
    full = term.sum(axis=-1) - 0.5 * (term[..., 0] + term[..., -1])
    odd = term[..., ::2].sum(axis=-1) - 0.5 * (term[..., 0] + term[..., -1])
    Jhat = hu * full
    Jc = 2.0 * hu * odd
    endf = 0.5 * hu * term[..., -1] / Jhat
    return Jhat, Jc, endf, U


def half_stable(z0):
    """(1 + tanh z0)/2 and (1 - tanh z0)/2 without cancellation."""
    return 1.0 / (1.0 + np.exp(-2.0 * z0)), 1.0 / (1.0 + np.exp(2.0 * z0))


def inverse_cdf(logf, u, refine, floor):
    """Position in [0,1] of the u-quantile of a density given by its log at
    uniformly spaced nodes on [0,1] (rows = draws)."""
    N, n = logf.shape
    lf = np.maximum(logf, logf.max(axis=1, keepdims=True) - floor)
    if refine > 1:
        nf = (n - 1) * refine + 1
        pos = np.arange(nf) / refine                      # in node units, 0..n-1
        i0 = np.minimum(np.floor(pos).astype(int), n - 2)
        st = np.clip(i0 - 1, 0, n - 4)
        p = pos - st
        W0 = -(p - 1) * (p - 2) * (p - 3) / 6.0
        W1 = p * (p - 2) * (p - 3) / 2.0
        W2 = -p * (p - 1) * (p - 3) / 2.0
        W3 = p * (p - 1) * (p - 2) / 6.0
        lf = lf[:, st] * W0 + lf[:, st + 1] * W1 + lf[:, st + 2] * W2 + lf[:, st + 3] * W3
    else:
        nf = n
    d = np.exp(lf - lf.max(axis=1, keepdims=True))
    mass = 0.5 * (d[:, :-1] + d[:, 1:])
    cdf = np.concatenate([np.zeros((N, 1)), np.cumsum(mass, axis=1)], axis=1)
    target = u * cdf[:, -1]
    idx = np.minimum(np.sum(cdf[:, 1:] < target[:, None], axis=1), nf - 2)
    rows = np.arange(N)
    f0 = d[rows, idx]
    f1 = d[rows, idx + 1]
    q = np.clip((target - cdf[rows, idx]) / mass[rows, idx], 0.0, 1.0)
    den = f0 + np.sqrt(f0 * f0 + q * (f1 * f1 - f0 * f0))
    t = np.where(den > 0, q * (f0 + f1) / np.where(den > 0, den, 1.0), q)
    return (idx + t) / (nf - 1)


def occ_marginal(S, nocc, priors, u=None, opts=None):
    o = dict(DEFAULTS)
    if opts:
        o.update(opts)
    S = np.asarray(S, dtype=float)
    N = S.shape[0]
    J = len(priors)
    nd, ns, nu = o["n_delta"], o["n_sigma"], o["n_u"]
    logm = np.full((N, J), np.nan)
    shell = np.full((N, J), np.nan)
    dlogm = np.full((N, J), np.nan)
    theta = None if u is None else np.full((N, 3, J), np.nan)
    reason = np.zeros(N, dtype=int)

    S11, S22, S12 = S[:, 0], S[:, 1], S[:, 2]
    with np.errstate(all="ignore"):
        computed = (S11 * S22 - S12 * S12) / (S11 * S22)
        omr2 = S[:, 3].copy() if S.shape[1] >= 4 else computed   # supplied 1 - r^2
    bad = ~np.isfinite(S).all(axis=1)
    reason[bad] = 1
    sel = (reason == 0) & ~((S11 > 0) & (S22 > 0))
    reason[sel] = 2
    if S.shape[1] >= 4:
        # a supplied 1 - r^2 must agree with the first three columns
        sel = (reason == 0) & ~(np.abs(omr2 - computed) <= 1e-6 * np.abs(computed) + 1e-12)
        reason[sel] = 9
    sel = (reason == 0) & (omr2 < -1e-12)
    reason[sel] = 3
    sel = (reason == 0) & ~(omr2 >= o["one_minus_r2_min"])       # also NaN
    reason[sel] = 4
    if not (nocc >= 2):
        reason[reason == 0] = 5

    # prior constants
    lz_sd = np.array([log_norm_sd(p["family"], p["scale"], p["tail_scale"], o["L_prior"]) for p in priors])
    lz_lkj = np.array([0.5 * math.log(math.pi) + math.lgamma(p["lkj"]) - math.lgamma(p["lkj"] + 0.5)
                       for p in priors])
    n = float(nocc)
    a1 = np.sqrt(np.where(reason == 0, S11, 1.0))
    a2 = np.sqrt(np.where(reason == 0, S22, 1.0))
    # Conflict allowance: a half-normal core of scale b pulls the SDs below the
    # values the likelihood prefers; the peak of the product then lies about
    # (a1 + a2)/b below the peak of each factor (exact for S12 = 0). Both cuts
    # are measured from that level, not from the separate maxima.
    hn_scales = [p["scale"] for p in priors if p["family"] == "halfnormal"]
    conflict = (a1 + a2) / min(hn_scales) if hn_scales else np.zeros(N)
    tau_base = tau_hi(n, o["L_lik"]) if nocc >= 2 else float("nan")
    Hall = 0.5 * np.log(2.0 * (tau_base + conflict))
    s_max_all = np.zeros(N)
    for p in priors:
        up = p["tail_scale"] * o["L_prior"] ** 0.25 * np.ones(N)
        if p["family"] == "halfnormal":
            up = np.minimum(up, p["scale"] * np.sqrt(2.0 * (o["L_prior"] + (a1 + a2) / p["scale"])))
        s_max_all = np.maximum(s_max_all, up)
    R1all = Hall - np.log(a1 / s_max_all)
    R2all = Hall - np.log(a2 / s_max_all)
    sel = (reason == 0) & ~((R1all > 0) & (R2all > 0))
    reason[sel] = 6
    if u is not None:
        ubad = ~((u > 0) & (u < 1)).all(axis=1)
    valid = np.flatnonzero(reason == 0)
    max_newton = 0

    vnode = np.arange(nd) / (nd - 1.0)
    tw_d = np.ones(nd); tw_d[0] = tw_d[-1] = 0.5
    tw_s = np.ones(ns); tw_s[0] = tw_s[-1] = 0.5
    twc_d = np.ones((nd + 1) // 2); twc_d[0] = twc_d[-1] = 0.5
    twc_s = np.ones((ns + 1) // 2); twc_s[0] = twc_s[-1] = 0.5
    frac_s = np.arange(ns) / (ns - 1.0)
    t0 = o["t0"]
    lkj_values = sorted(set(p["lkj"] for p in priors))

    def geometry(delta, w, absr, omr, sgn, lo1, lo2, H):
        """Slice quantities for delta (B x K): limits of y, q, cosh, g, z0."""
        sh = np.sinh(delta)
        ch = np.cosh(delta)
        g = np.sqrt(sh * sh + w * w)
        q = ch + g
        s_lo = np.maximum(lo1 - 0.5 * delta, lo2 + 0.5 * delta)
        # vartheta = sqrt(q) exp(sigma); y = log(expm1(vartheta / t0))
        y_hi = np.log(np.expm1(np.exp(H) / t0)) * np.ones_like(delta)
        y_lo = np.log(np.expm1(np.sqrt(q) * np.exp(s_lo) / t0))
        length = np.maximum(y_hi - y_lo, 0.0)
        den = 2.0 * np.sinh(0.5 * delta) ** 2 + omr       # cosh(delta) - |r|
        z0 = sgn * 0.25 * np.log((ch + absr) / den)
        return y_lo, length, q, ch, g, z0

    def sigma_of_y(y, q):
        """sigma and d sigma / d y on the softplus map."""
        ey = np.exp(y)
        sp = np.log1p(ey)                                  # vartheta / t0
        return np.log(t0 * sp) - 0.5 * np.log(q), ey / ((1.0 + ey) * sp)

    def table(sig, ch, g, z0, mexp):
        """log of the likelihood table and inner self-check tables."""
        T = np.exp(2.0 * sig)
        c = 0.5 * T * g
        Jhat, Jc, endf, _ = inner_integral(c, z0, mexp, nu, o["L_u"])
        az = np.abs(z0)
        lcz = az + np.log1p(np.exp(-2.0 * az)) - math.log(2.0)
        LT = 2.0 * (n - 1.0) * sig - 0.5 * T * ch + mexp * lcz - c + np.log(Jhat)
        return LT, Jc / Jhat, endf

    for a in range(0, len(valid), o["chunk"]):
        ix = valid[a:a + o["chunk"]]
        B = len(ix)
        A1 = a1[ix][:, None]; A2 = a2[ix][:, None]
        w = np.sqrt(omr2[ix])[:, None]
        rr = S12[ix][:, None] / (A1 * A2)
        absr = np.sqrt(np.maximum(1.0 - w * w, 0.0))
        omr = w * w / (1.0 + absr)
        sgn = np.where(rr >= 0, 1.0, -1.0)
        H = Hall[ix][:, None]
        s_max = s_max_all[ix][:, None]
        lo1 = np.log(A1 / s_max); lo2 = np.log(A2 / s_max)
        R1 = H - lo1; R2 = H - lo2
        b1 = np.arcsinh(R1 / w); b2 = np.arcsinh(R2 / w)
        f = np.minimum(o["ridge_max_fraction"], o["ridge_nodes"] * (b1 + b2) / (nd - 1.0))
        delta, nit = delta_of_v(vnode[None, :] * np.ones((B, 1)), R1, R2, w, f, b1, b2)
        max_newton = max(max_newton, nit)
        ddv = 1.0 / ((1.0 - f) / (R1 + R2) + f / ((b1 + b2) * np.sqrt(delta ** 2 + w ** 2)))
        y_lo, length, q, ch, g, z0 = geometry(delta, w, absr, omr, sgn, lo1, lo2, H)
        yy = y_lo[:, :, None] + length[:, :, None] * frac_s[None, None, :]
        sig, dsdy = sigma_of_y(yy, q[:, :, None])
        hs = length / (ns - 1.0)
        wd = tw_d[None, :] * ddv / (nd - 1.0)                # delta weights, B x nd
        s1 = A1[:, :, None] * np.exp(-(sig + 0.5 * delta[:, :, None]))
        s2 = A2[:, :, None] * np.exp(-(sig - 0.5 * delta[:, :, None]))
        for eta in lkj_values:
            mexp = n - 2.0 * eta
            LT, cratio, endf = table(sig, ch[:, :, None], g[:, :, None], z0[:, :, None], mexp)
            for j, p in enumerate(priors):
                if p["lkj"] != eta:
                    continue
                c4 = p["tail_scale"] ** 4
                Ej = LT - (s1 ** 4 + s2 ** 4) / c4
                if p["family"] == "halfnormal":
                    Ej = Ej - 0.5 * (s1 ** 2 + s2 ** 2) / p["scale"] ** 2
                    mx = Ej.reshape(B, -1).max(axis=1)
                    P = np.exp(Ej - mx[:, None, None]) * dsdy
                else:
                    mx = Ej.reshape(B, -1).max(axis=1)
                    k3 = 3.0 * p["scale"] ** 2
                    P = np.exp(Ej - mx[:, None, None]) * dsdy / ((1.0 + s1 ** 2 / k3) * (1.0 + s2 ** 2 / k3)) ** 2
                D = hs * (P * tw_s[None, None, :]).sum(axis=2)       # slice integrals, B x nd
                tot = (wd * D).sum(axis=1)
                const = (1.0 - n) * np.log(A1[:, 0] * A2[:, 0]) - 2.0 * lz_sd[j] - lz_lkj[j]
                logm[ix, j] = mx + np.log(tot) + const
                # coarse grid: every other node in each of the three dimensions
                Pc = (P * cratio)[:, ::2, ::2]
                Dc = 2.0 * hs[:, ::2] * (Pc * twc_s[None, None, :]).sum(axis=2)
                wdc = twc_d[None, :] * ddv[:, ::2] * 2.0 / (nd - 1.0)
                totc = (wdc * Dc).sum(axis=1)
                dlogm[ix, j] = np.log(totc) - np.log(tot)
                # mass in the outermost shell of the three-dimensional grid
                edge = hs * 0.5 * (P[:, :, 0] + P[:, :, -1])
                inner_end = hs * (P[:, :, 1:-1] * endf[:, :, 1:-1]).sum(axis=2)
                sh = (wd * (edge + inner_end)).sum(axis=1) \
                    + wd[:, 0] * (D[:, 0] - edge[:, 0] - inner_end[:, 0]) \
                    + wd[:, -1] * (D[:, -1] - edge[:, -1] - inner_end[:, -1])
                shell[ix, j] = sh / tot
                if u is None:
                    continue
                # ---- conditional redraw of (delta, sigma, u) under prior j ----
                uu = u[ix]
                with np.errstate(divide="ignore"):
                    ld = np.log(ddv * D)
                vstar = inverse_cdf(ld, uu[:, 0], o["refine"], o["floor"])
                dstar, _ = delta_of_v(vstar[:, None], R1, R2, w, f, b1, b2)
                y_lo2, len2, q2s, ch2, g2, z02 = geometry(dstar, w, absr, omr, sgn, lo1, lo2, H)
                y2 = y_lo2 + len2 * frac_s[None, :]                  # B x ns
                sg2, dsdy2 = sigma_of_y(y2, q2s)
                LT2, _, _ = table(sg2, ch2, g2, z02, mexp)
                q1 = A1 * np.exp(-(sg2 + 0.5 * dstar))
                q2 = A2 * np.exp(-(sg2 - 0.5 * dstar))
                l2 = LT2 - (q1 ** 4 + q2 ** 4) / c4 + log_core(q1, p["family"], p["scale"]) \
                    + log_core(q2, p["family"], p["scale"]) + np.log(dsdy2)
                fstar = inverse_cdf(l2, uu[:, 1], o["refine"], o["floor"])
                sstar, _ = sigma_of_y(y_lo2[:, 0] + len2[:, 0] * fstar, q2s[:, 0])
                # correlation: two-sided grid in u = 2 (z - z0)
                Tst = np.exp(2.0 * sstar)
                cst = 0.5 * Tst * g2[:, 0]
                U = u_range(cst, mexp, o["L_u"])
                nr = o["n_rho"]
                ug = U[:, None] * (2.0 * np.arange(nr) / (nr - 1.0) - 1.0)
                Eu = np.exp(ug)
                l3 = -cst[:, None] * (Eu - 1.0) ** 2 / (2.0 * Eu)
                if mexp != 0.0:
                    pp, qq = half_stable(z02)
                    rE = np.sqrt(Eu)
                    l3 = l3 + mexp * np.log(pp * rE + qq / rE)
                ustar = U * (2.0 * inverse_cdf(l3, uu[:, 2], 1, 700.0) - 1.0)
                zstar = z02[:, 0] + 0.5 * ustar
                rho = np.clip(np.tanh(zstar), -(1.0 - 2.220446049250313e-16), 1.0 - 2.220446049250313e-16)
                th = np.stack([A1[:, 0] * np.exp(-(sstar + 0.5 * dstar[:, 0])),
                               A2[:, 0] * np.exp(-(sstar - 0.5 * dstar[:, 0])), rho], axis=1)
                th[ubad[ix]] = np.nan
                theta[ix, :, j] = th

    bad = ~np.isfinite(logm)
    logm[bad] = np.nan
    if u is not None:
        for j in range(J):
            theta[bad[:, j], :, j] = np.nan
    reason[(reason == 0) & bad.any(axis=1)] = 7
    if u is not None:
        reason[(reason == 0) & ubad] = 8
    logw = logm[:, 1:] - logm[:, [0]]
    dlogw = dlogm[:, 1:] - dlogm[:, [0]]
    ok = np.isfinite(logm) & (shell <= o["tol_shell"]) & (np.abs(dlogm) <= o["tol_logm"])
    ok_weight = ok[:, 1:] & ok[:, [0]] & (np.abs(dlogw) <= o["tol_logm"])
    return dict(logm=logm, logw=logw, theta=theta,
                quad=dict(shell=shell, dlogm=dlogm, dlogw=dlogw, ok=ok, ok_weight=ok_weight,
                          reason=reason, s_max=s_max_all, H=Hall, newton_iterations=max_newton,
                          log_norm_sd=lz_sd, log_norm_lkj=lz_lkj, options=o))
