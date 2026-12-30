#!/usr/bin/env python3
"""Design evidence for psyrat_gamma_difftrt_occ_marginal.m.

Runs prototype_quadrature.py (the Python port of the MATLAB algorithm) on the
inputs of tests/TestGammaDifftrtOccMarginal.m and on random inputs, and writes
what it finds to design_evidence.json. The MATLAB tests do NOT read that file.
Its purpose is to record, reproducibly, the error measurements quoted in the
header of the MATLAB file and next to the tolerances in the test file, which
were chosen before MATLAB was run.

Usage:  python3 design_evidence.py                    (about 15 minutes, one core)
        python3 design_evidence.py fitted_redraw      (recompute named sections only)
"""
import json
import math
import os
import time

import numpy as np

import prototype_quadrature as pq

HERE = os.path.dirname(os.path.abspath(__file__))
REF = json.load(open(os.path.join(HERE, "reference.json")))
METHOD_B = json.load(open(os.path.join(HERE, "reference_method_b.json")))
FINE = dict(n_delta=257, n_sigma=129, n_u=65)          # "much finer grid" of the port


def readbin(name, rows, cols):
    return np.fromfile(os.path.join(HERE, name), dtype="<f4").astype(float).reshape((rows, cols), order="F")


def priors_of(set_name):
    ps = REF["prior_sets"][set_name]
    return [dict(family=f, scale=s, tail_scale=ps["tail_scale"], lkj=ps["lkj"])
            for f, s in zip(ps["family"], ps["scale"])]


def fnum(x):
    return float(x)


def section_reference_cases():
    rows = []
    for c in REF["cases"]:
        S = np.array([[c["S11"], c["S22"], c["S12"]]])
        R = pq.occ_marginal(S, c["nocc"], priors_of(c["prior_set"]), None, {})
        rows.append({"id": c["id"],
                     "max_abs_error_logm": fnum(np.abs(R["logm"][0] - np.array(c["logm"])).max()),
                     "max_abs_half_resolution_change": fnum(np.abs(R["quad"]["dlogm"]).max()),
                     "max_shell": fnum(R["quad"]["shell"].max()),
                     "all_ok": bool(R["quad"]["ok"].all() and R["quad"]["ok_weight"].all())})
    return {"rows": rows,
            "max_abs_error_logm": max(r["max_abs_error_logm"] for r in rows),
            "max_abs_half_resolution_change": max(r["max_abs_half_resolution_change"] for r in rows),
            "max_shell": max(r["max_shell"] for r in rows),
            "all_ok": all(r["all_ok"] for r in rows)}


def draw_S(rng, N, n, sd_scale):
    s = np.abs(rng.standard_normal((N, 2))) * sd_scale
    rho = rng.uniform(-1, 1, N)
    z = rng.standard_normal((N, n, 2))
    o1 = s[:, [0]] * z[:, :, 0]
    o2 = s[:, [1]] * (rho[:, None] * z[:, :, 0] + np.sqrt(1 - rho[:, None] ** 2) * z[:, :, 1])
    return np.stack([(o1 * o1).sum(1), (o2 * o2).sum(1), (o1 * o2).sum(1)], axis=1)


def section_random_S():
    rng = np.random.default_rng(7)
    pri = priors_of("default")
    out = []
    for n, scale, N in [(2, 0.15, 3000), (2, 0.5, 1500), (3, 0.15, 1500), (2, 0.02, 1000)]:
        S = draw_S(rng, N, n, scale)
        t = time.time()
        R = pq.occ_marginal(S, n, pri, None, {})
        dt = time.time() - t
        F = pq.occ_marginal(S, n, pri, None, FINE)
        err = np.abs(R["logm"] - F["logm"])
        cf = np.abs(R["quad"]["dlogm"])
        small = S[:, :2].max(axis=1) <= 1.0
        out.append({"nocc": n, "sd_scale": scale, "draws": N,
                    "largest_diagonal_of_S": fnum(S[:, :2].max()),
                    "smallest_one_minus_r2": fnum(((S[:, 0] * S[:, 1] - S[:, 2] ** 2) / (S[:, 0] * S[:, 1])).min()),
                    "max_abs_error_logm_vs_fine_grid": fnum(np.nanmax(err)),
                    "max_abs_half_resolution_change": fnum(np.nanmax(cf)),
                    "max_abs_half_resolution_change_S_at_most_1": fnum(np.nanmax(cf[small])),
                    "values_flagged": int((~R["quad"]["ok"]).sum()),
                    "values_flagged_S_at_most_1": int((~R["quad"]["ok"][small]).sum()),
                    "values": int(cf.size), "max_shell": fnum(np.nanmax(R["quad"]["shell"])),
                    "reasons": np.bincount(R["quad"]["reason"]).tolist(),
                    "numpy_microseconds_per_draw_no_redraw": 1e6 * dt / N})
    return out


def section_near_singular():
    rng = np.random.default_rng(11)
    pri = priors_of("default")
    N = 600
    S11 = np.exp(rng.uniform(np.log(1e-4), 0.0, N))
    S22 = np.minimum(S11 * np.exp(rng.normal(0, 1.0, N)), 1.0)
    omr2 = 10 ** rng.uniform(-14, -5, N)
    r = np.sqrt(1 - omr2) * rng.choice([-1, 1], N)
    S4 = np.stack([S11, S22, r * np.sqrt(S11 * S22), omr2], axis=1)
    R = pq.occ_marginal(S4, 2, pri, None, {})
    F = pq.occ_marginal(S4, 2, pri, None, FINE)
    R3 = pq.occ_marginal(S4[:, :3], 2, pri, None, {})
    err = np.abs(R["logm"] - F["logm"])
    cf = np.abs(R["quad"]["dlogm"])
    d3 = np.abs(R3["logm"] - R["logm"])
    out = []
    for lo, hi in [(-14, -12), (-12, -10), (-10, -8), (-8, -5)]:
        m = (np.log10(omr2) >= lo) & (np.log10(omr2) < hi)
        m3 = m & (R3["quad"]["reason"] == 0)
        out.append({"log10_one_minus_r2_from": lo, "to": hi, "draws": int(m.sum()),
                    "max_abs_error_logm_vs_fine_grid": fnum(err[m].max()),
                    "max_abs_half_resolution_change": fnum(cf[m].max()),
                    "values_flagged": int((~R["quad"]["ok"][m]).sum()),
                    "three_columns_computed": int(m3.sum()),
                    "max_abs_change_three_columns_vs_supplied": fnum(d3[m3].max()) if m3.any() else None})
    return out


def section_inner_integral():
    rows = []
    for row in METHOD_B["closed_form_check"]["rows"]:
        c = np.array([row["c"]]); z0 = np.array([row["z0"]]); m = float(row["m"])
        Jhat, Jc, endf, U = pq.inner_integral(c, z0, m, pq.DEFAULTS["n_u"], pq.DEFAULTS["L_u"])
        az = abs(row["z0"])
        lcz = az + math.log1p(math.exp(-2 * az)) - math.log(2)
        rows.append({"m": row["m"], "c": row["c"], "z0": row["z0"],
                     "error_logJ": m * lcz + math.log(Jhat[0]) - math.log(row["closed_scaled"]),
                     "half_resolution_change": math.log(Jc[0] / Jhat[0]),
                     "end_fraction": fnum(endf[0])})
    def worst(sel):
        return max(abs(r["error_logJ"]) for r in rows if sel(r))
    return {"rows": rows,
            "max_abs_error_c_at_least_0p05_m_0_to_2": worst(lambda r: r["c"] >= 0.05 and r["m"] <= 2),
            "max_abs_error_c_1e-3_m_0_to_2": worst(lambda r: r["c"] == 1e-3 and r["m"] <= 2),
            "max_abs_error_c_1e-6_m_0_to_1": worst(lambda r: r["c"] == 1e-6 and r["m"] <= 1)}


def section_redraw():
    U = readbin("uniforms.bin", 20000, 3)
    out = {}
    hi = dict(n_delta=257, n_sigma=193, n_u=33, refine=16, n_rho=2049, chunk=4)
    for cid, det in REF["details"].items():
        c = [x for x in REF["cases"] if x["id"] == cid][0]
        pri = priors_of(c["prior_set"])
        S = np.tile([c["S11"], c["S22"], c["S12"]], (20000, 1))
        th = pq.occ_marginal(S, c["nocc"], pri, U, {})["theta"]
        N = 20000
        zs = []
        devs = []
        ratios = []            # deviation over the bound the MATLAB test applies
        for j, ref in enumerate(det["priors"]):
            def cmp(emp, p):
                devs.append(emp - p)
                zs.append((emp - p) / math.sqrt(max(p * (1 - p), 1e-12) / N))
                ratios.append(abs(emp - p) / (5 * math.sqrt(max(p * (1 - p), 0.0) / N) + 5e-4))
            for pt, p in zip(ref["s1_points"], ref["s1_cdf"]):
                cmp(np.mean(th[:, 0, j] <= pt), p)
            for pt, p in zip(ref["s2_points"], ref["s2_cdf"]):
                cmp(np.mean(th[:, 1, j] <= pt), p)
            for pt, p in zip(ref["rho_points"], ref["rho_cdf"]):
                cmp(np.mean(th[:, 2, j] <= pt), p)
            cmp(np.mean((th[:, 0, j] <= ref["cross_a"]) & (th[:, 1, j] <= ref["cross_b"])),
                ref["p_s1_le_a_and_s2_le_b"])
            cmp(np.mean((th[:, 1, j] <= ref["cross_b"]) & (th[:, 2, j] <= ref["cross_c"])),
                ref["p_s2_le_b_and_rho_le_c"])
            h = th[:, 0, j] * th[:, 1, j] * th[:, 2, j]
            zs.append((h.mean() - ref["mean_s1_s2_rho"]) / (h.std(ddof=1) / math.sqrt(N)))
            ratios.append(abs(h.mean() - ref["mean_s1_s2_rho"])
                          / (5 * h.std(ddof=1) / math.sqrt(N) + 5e-4 * np.mean(np.abs(h))))
        # deterministic error of the redraw map: same uniforms, much finer grids
        a = th[:1500]
        b = pq.occ_marginal(S[:1500], c["nocc"], pri, U[:1500], hi)["theta"]
        d1 = np.log(a[:, 0, :] / b[:, 0, :]); d2 = np.log(a[:, 1, :] / b[:, 1, :])
        dz = np.arctanh(a[:, 2, :]) - np.arctanh(b[:, 2, :])
        out[cid] = {"comparisons": len(zs), "max_abs_z": fnum(np.abs(zs).max()),
                    "max_ratio_to_test_bound": fnum(max(ratios)),
                    "reference": REF["detail_source"][cid],
                    "max_abs_cdf_deviation": fnum(np.abs(devs).max()),
                    "map_error_vs_fine_grid": {
                        "max_abs_dlog_s": fnum(max(np.abs(d1).max(), np.abs(d2).max())),
                        "rms_dlog_s": fnum(math.sqrt(0.5 * ((d1 ** 2).mean() + (d2 ** 2).mean()))),
                        "max_abs_mean_dlog_s": fnum(max(np.abs(d1.mean(axis=0)).max(), np.abs(d2.mean(axis=0)).max())),
                        "max_abs_d_atanh_rho": fnum(np.abs(dz).max()),
                        "rms_d_atanh_rho": fnum(math.sqrt((dz ** 2).mean()))}}
    return out


def section_importance():
    U = readbin("uniforms.bin", 20000, 3)[:8000]
    mom = REF["prior_moments"]["default"]
    cores = list(zip(mom["family"], mom["scale"]))[1:]
    out = {}
    for name, nocc, fitted in [("synthetic_nocc2", 2, ("halfnormal", 0.15)),
                               ("synthetic_nocc3", 3, ("halft3", 0.35))]:
        X = readbin(name + ".bin", 8000, 3 + 2 * nocc)
        th_old = X[:, :3]
        O1 = X[:, 3:3 + nocc]; O2 = X[:, 3 + nocc:]
        S = np.stack([(O1 * O1).sum(1), (O2 * O2).sum(1), (O1 * O2).sum(1)], axis=1)
        pri = [dict(family=fitted[0], scale=fitted[1], tail_scale=1.0, lkj=1.0)] + \
              [dict(family=f, scale=s, tail_scale=1.0, lkj=1.0) for f, s in cores]
        R = pq.occ_marginal(S, nocc, pri, U, {})
        rows = []
        for j in range(1, 7):
            fam, sc = cores[j - 1]
            k = [i for i in range(7) if mom["family"][i] == fam and mom["scale"][i] == sc][0]
            ms2 = mom["mean_s2"][k]; mnl = mom["mean_s2_over_1_plus_s2"][k]
            w = np.exp(R["logw"][:, j - 1]); wn = w / w.sum()
            rec = {"alternative": "%s %.2f" % (fam, sc),
                   "ess_fraction": fnum(1.0 / np.sum(wn ** 2) / len(w)),
                   "mean_weight": fnum(w.mean()),
                   "mean_weight_z": fnum((w.mean() - 1) / (w.std(ddof=1) / math.sqrt(len(w)))) if w.std() > 0 else 0.0,
                   "flagged": int((~R["quad"]["ok"][:, j]).sum()), "quantities": {}}
            for label, refv, fun in [
                    ("s1^2", ms2, lambda t: t[:, 0] ** 2),
                    ("s2^2", ms2, lambda t: t[:, 1] ** 2),
                    ("s1*s2*rho", 0.0, lambda t: t[:, 0] * t[:, 1] * t[:, 2]),
                    ("s1^2/(1+s1^2)", mnl, lambda t: t[:, 0] ** 2 / (1 + t[:, 0] ** 2)),
                    ("(s1*s2*rho)^2", ms2 * ms2 * mom["mean_rho2"], lambda t: (t[:, 0] * t[:, 1] * t[:, 2]) ** 2)]:
                h = fun(R["theta"][:, :, j]); est = np.sum(wn * h)
                se = math.sqrt(np.sum(wn ** 2 * (h - est) ** 2))
                ho = fun(th_old); esto = np.sum(wn * ho)
                seo = math.sqrt(np.sum(wn ** 2 * (ho - esto) ** 2))
                rec["quantities"][label] = {
                    "reference": refv, "z_with_redraw": fnum((est - refv) / se),
                    "z_stored_theta_no_redraw": fnum((esto - refv) / seo),
                    "ratio_stored_theta_to_reference": fnum(esto / refv) if refv else None}
            rows.append(rec)
        out[name] = {"fitted": "%s %.2f" % fitted, "reasons": np.bincount(R["quad"]["reason"]).tolist(),
                     "flagged_fitted": int((~R["quad"]["ok"][:, 0]).sum()), "rows": rows}
    return out


def section_broken_grid():
    c = [x for x in REF["cases"] if x["id"] == "n2_typical"][0]
    S = np.array([[c["S11"], c["S22"], c["S12"]]])
    pri = priors_of("default")
    out = []
    for label, SS, o in [("defaults", S, {}),
                         ("L_u = 0.5", S, dict(L_u=0.5)),
                         ("L_prior = 0.5", S, dict(L_prior=0.5)),
                         ("L_lik = 1", S, dict(L_lik=1.0)),
                         ("n_delta = n_sigma = 9, n_u = 5", S, dict(n_delta=9, n_sigma=9, n_u=5)),
                         ("S = diag(1e-30)", np.array([[1e-30, 1e-30, 0.0]]), {}),
                         ("S = diag(400)", np.array([[400.0, 400.0, 0.0]]), {})]:
        R = pq.occ_marginal(SS, 2, pri, None, o)
        out.append({"case": label, "shell": R["quad"]["shell"][0].tolist(),
                    "abs_half_resolution_change": np.abs(R["quad"]["dlogm"][0]).tolist(),
                    "ok": R["quad"]["ok"][0].tolist(), "reason": int(R["quad"]["reason"][0])})
    return out


def section_rejected_grids():
    """Two smaller grids that were tried first, on the inputs that ruled them out."""
    pri = priors_of("default")
    rng = np.random.default_rng(7)
    S = draw_S(rng, 3000, 2, 0.15)                     # the first set of section_random_S
    small = S[:, :2].max(axis=1) <= 1.0
    out = {}
    for label, o in [("n_sigma_33", dict(n_sigma=33)), ("n_sigma_41", dict(n_sigma=41)), ("default", {})]:
        R = pq.occ_marginal(S, 2, pri, None, o)
        cf = np.abs(R["quad"]["dlogm"])
        out["random_S_scale_0p15_" + label] = {
            "max_abs_half_resolution_change_S_at_most_1": fnum(cf[small].max()),
            "values_flagged_S_at_most_1": int((~R["quad"]["ok"][small]).sum()),
            "values_flagged_by_prior": (~R["quad"]["ok"][small]).sum(axis=0).tolist()}
    rng = np.random.default_rng(11)                    # the inputs of section_near_singular
    N = 600
    S11 = np.exp(rng.uniform(np.log(1e-4), 0.0, N))
    S22 = np.minimum(S11 * np.exp(rng.normal(0, 1.0, N)), 1.0)
    omr2 = 10 ** rng.uniform(-14, -5, N)
    r = np.sqrt(1 - omr2) * rng.choice([-1, 1], N)
    S4 = np.stack([S11, S22, r * np.sqrt(S11 * S22), omr2], axis=1)
    m = omr2 < 1e-12
    F = pq.occ_marginal(S4[m], 2, pri, None, FINE)
    for label, o in [("n_delta_65", dict(n_delta=65)), ("default", {})]:
        R = pq.occ_marginal(S4[m], 2, pri, None, o)
        out["one_minus_r2_below_1e-12_" + label] = {
            "draws": int(m.sum()),
            "max_abs_error_logm_vs_fine_grid": fnum(np.abs(R["logm"] - F["logm"]).max()),
            "max_abs_half_resolution_change": fnum(np.abs(R["quad"]["dlogm"]).max()),
            "values_flagged": int((~R["quad"]["ok"]).sum())}
    return out


def section_fitted_redraw():
    """Redraws under the FITTED prior on the synthetic draws: with no likelihood they
    are draws from the fitted prior, so their plain means must match its moments."""
    U = readbin("uniforms.bin", 20000, 3)[:8000]
    mom = REF["prior_moments"]["default"]
    out = {}
    for name, nocc, fitted in [("synthetic_nocc2", 2, ("halfnormal", 0.15)),
                               ("synthetic_nocc3", 3, ("halft3", 0.35))]:
        X = readbin(name + ".bin", 8000, 3 + 2 * nocc)
        O1 = X[:, 3:3 + nocc]; O2 = X[:, 3 + nocc:]
        S = np.stack([(O1 * O1).sum(1), (O2 * O2).sum(1), (O1 * O2).sum(1)], axis=1)
        pri = [dict(family=fitted[0], scale=fitted[1], tail_scale=1.0, lkj=1.0)]
        t = pq.occ_marginal(S, nocc, pri, U, {})["theta"][:, :, 0]
        k = [i for i in range(7) if mom["family"][i] == fitted[0] and mom["scale"][i] == fitted[1]][0]
        ms2 = mom["mean_s2"][k]; mnl = mom["mean_s2_over_1_plus_s2"][k]
        zs = {}
        for label, refv, h in [("s1^2", ms2, t[:, 0] ** 2), ("s2^2", ms2, t[:, 1] ** 2),
                               ("s1*s2*rho", 0.0, t[:, 0] * t[:, 1] * t[:, 2]),
                               ("s1^2/(1+s1^2)", mnl, t[:, 0] ** 2 / (1 + t[:, 0] ** 2)),
                               ("(s1*s2*rho)^2", ms2 * ms2 * mom["mean_rho2"], (t[:, 0] * t[:, 1] * t[:, 2]) ** 2)]:
            zs[label] = fnum((h.mean() - refv) / (h.std(ddof=1) / math.sqrt(len(h))))
        out[name] = zs
    return out


def section_quantile_map():
    """Redraws at the fixed uniforms of reference.json against the exact
    quantiles computed by conditional_reference.R (no Monte Carlo error)."""
    out = []
    for q in REF["quantile_map"]:
        c = [x for x in REF["cases"] if x["id"] == q["case_id"]][0]
        ps = REF["prior_sets"][q["prior_set"]]
        U = np.array(q["uniforms"])
        S = np.tile([c["S11"], c["S22"], c["S12"]], (len(U), 1))
        worst = np.zeros(3)
        for pr in q["priors"]:
            pri = [dict(family=pr["family"], scale=pr["scale"], tail_scale=ps["tail_scale"], lkj=ps["lkj"])]
            th = pq.occ_marginal(S, c["nocc"], pri, U, {})["theta"][:, :, 0]
            worst = np.maximum(worst, [np.abs(np.log(th[:, 0]) - np.array(pr["log_s1"])).max(),
                                       np.abs(np.log(th[:, 1]) - np.array(pr["log_s2"])).max(),
                                       np.abs(np.arctanh(th[:, 2]) - np.array(pr["atanh_rho"])).max()])
        out.append({"case": q["case_id"], "priors": len(q["priors"]), "uniform_rows": len(U),
                    "max_abs_dlog_s1": fnum(worst[0]), "max_abs_dlog_s2": fnum(worst[1]),
                    "max_abs_d_atanh_rho": fnum(worst[2]),
                    "largest_abs_atanh_rho_in_reference": fnum(max(np.abs(pr["atanh_rho"]).max() for pr in q["priors"]))})
    return {"rows": out, "max_over_all": max(max(r["max_abs_dlog_s1"], r["max_abs_dlog_s2"], r["max_abs_d_atanh_rho"]) for r in out)}


CALIBRATION_SETS = [("synthetic_nocc2", 2, "halfnormal", 0.15), ("calibration_nocc2_halft3_050", 2, "halft3", 0.50),
                    ("calibration_nocc2_halfnormal_005", 2, "halfnormal", 0.05),
                    ("synthetic_nocc3", 3, "halft3", 0.35), ("calibration_nocc3_halfnormal_015", 3, "halfnormal", 0.15),
                    ("calibration_nocc3_halfnormal_005", 3, "halfnormal", 0.05)]


def calibration_statistics(theta, redraw, S, nocc, min_bin=100):
    """Sign statistics of the calibration test, as tests/TestGammaDifftrtOccMarginal.m
    computes them. Returns rows (bin label, n, nine standardized counts)."""
    eps = 2.220446049250313e-16
    def coords(t):
        return np.column_stack([np.log(t[:, 0]), np.log(t[:, 1]),
                                np.arctanh(np.clip(t[:, 2], -(1 - eps), 1 - eps))])
    a = coords(theta); b = coords(redraw)
    size = np.log(S[:, 0] * S[:, 1])
    omr2 = (S[:, 0] * S[:, 1] - S[:, 2] ** 2) / (S[:, 0] * S[:, 1])
    qs = np.quantile(size, [0.25, 0.5, 0.75])
    bins = [("all", np.ones(len(size), bool)),
            ("size quarter 1", size < qs[0]), ("size quarter 2", (size >= qs[0]) & (size < qs[1])),
            ("size quarter 3", (size >= qs[1]) & (size < qs[2])), ("size quarter 4", size >= qs[2])]
    edges = [1e-5, 1e-3, 1e-1, 1.0000001] if nocc == 2 else [0.0, 0.1, 0.5, 1.0000001]
    for lo, hi in zip(edges[:-1], edges[1:]):
        bins.append(("1-r^2 in [%g, %g)" % (lo, hi), (omr2 >= lo) & (omr2 < hi)))
    rows = []
    for label, m in bins:
        n = int(m.sum())
        if n < min_bin:
            rows.append((label, n, None))
            continue
        x = a[m]; y = b[m]
        med = np.median(np.vstack([x, y]), axis=0)
        counts = []
        for k in range(3):
            counts.append(np.sum(y[:, k] < x[:, k]))                                  # location
        for k in range(3):
            counts.append(np.sum(np.abs(y[:, k] - med[k]) < np.abs(x[:, k] - med[k])))  # spread
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            counts.append(np.sum((y[:, i] - med[i]) * (y[:, j] - med[j]) < (x[:, i] - med[i]) * (x[:, j] - med[j])))
        z = (np.array(counts) - n / 2.0) / math.sqrt(n / 4.0)
        rows.append((label, n, z))
    return rows


def section_calibration():
    """Calibration of the joint redraw on prior-predictive draws: (theta, S) and
    (redraw, S) must be exchangeable."""
    U = readbin("uniforms.bin", 20000, 3)[:8000]
    out = []
    worst = 0.0
    tests = 0
    for name, nocc, fam, sc in CALIBRATION_SETS:
        X = readbin(name + ".bin", 8000, 3 + 2 * nocc)
        O1 = X[:, 3:3 + nocc]; O2 = X[:, 3 + nocc:]
        S = np.stack([(O1 * O1).sum(1), (O2 * O2).sum(1), (O1 * O2).sum(1)], axis=1)
        R = pq.occ_marginal(S, nocc, [dict(family=fam, scale=sc, tail_scale=1.0, lkj=1.0)], U, {})
        good = R["quad"]["reason"] == 0
        rows = calibration_statistics(X[good, :3], R["theta"][good, :, 0], S[good], nocc)
        rec = {"set": name, "nocc": nocc, "prior": "%s %.2f" % (fam, sc), "usable": int(good.sum()), "bins": []}
        for label, n, z in rows:
            rec["bins"].append({"bin": label, "n": n, "z": None if z is None else [fnum(v) for v in z]})
            if z is not None:
                worst = max(worst, float(np.abs(z).max()))
                tests += len(z)
        out.append(rec)
    return {"sets": out, "tests": tests, "max_abs_z": worst}


def pareto_k_of_weights(w):
    """Shape k of a generalized Pareto distribution fitted to the largest weights
    (Zhang and Stephens estimator with the weak prior of the loo package, tail
    size min(0.2 N, 3 sqrt(N))). Transcribed from the unit 8a review's
    weights_study.py so that its figure can be compared on other samples; the
    toolbox's own estimator is psyrat_pareto_khat.m and was not run here."""
    w = np.sort(w); N = len(w); M = int(min(0.2 * N, 3 * math.sqrt(N)))
    x = np.sort(w[-M:] - w[-M - 1]); n = len(x); m = 30 + int(math.sqrt(n))
    j = np.arange(1, m + 1)
    theta = 1 / x[-1] + (1 - np.sqrt(m / (j - 0.5))) / 3 / x[int(n / 4 + 0.5) - 1]
    k = np.array([np.mean(np.log1p(-t * x)) for t in theta])
    L = n * (np.log(-theta / k) - k - 1)
    wt = 1 / np.array([np.sum(np.exp(L - l)) for l in L])
    kk = np.mean(np.log1p(-np.sum(theta * wt) * x))
    # The sign: k = mean(log1p(-theta*x)) is positive for a heavy tail, and the weak prior of loo
    # is (n*k + 10*0.5)/(n + 10). Until 2026-11-19 this line returned the negative of that value,
    # as the review's weights_study.py does. Checked against posterior::pareto_khat 1.6.0.
    return fnum((n * kk + 5) / (n + 10))


def section_weight_overlap():
    """Kish effective sample size of the weights on S DRAWN FROM THE MODEL under
    the shipped fitted prior: an expectation for planning, not a property of any
    real result. "prior": theta from the fitted prior (no information about the
    occasions). A number: both occasion SDs fixed at it, rho = 0 (data that pin
    them). 3,000 draws per set, three seeds for "prior", one otherwise."""
    pri = priors_of("default")
    alternatives = ["%s %.2f" % (p["family"], p["scale"]) for p in pri[1:]]

    def make_S(rng, scn, n, N):
        if scn == "prior":
            got = []
            while sum(len(o) for o in got) < 2 * N:
                sd = np.abs(rng.standard_normal(8 * N)) * 0.15
                got.append(sd[rng.random(8 * N) < np.exp(-sd ** 4)])
            sd = np.concatenate(got); s1 = sd[:N]; s2 = sd[N:2 * N]; rho = rng.uniform(-1, 1, N)
        else:
            s1 = np.full(N, float(scn)); s2 = s1.copy(); rho = np.zeros(N)
        z = rng.standard_normal((N, n, 2))
        o1 = z[:, :, 0] * s1[:, None]
        o2 = s2[:, None] * (rho[:, None] * z[:, :, 0] + np.sqrt(1 - rho[:, None] ** 2) * z[:, :, 1])
        return np.stack([(o1 * o1).sum(1), (o2 * o2).sum(1), (o1 * o2).sum(1)], axis=1)

    rows = []
    for n in (2, 3):
        for scn in ["prior", "0.03", "0.075", "0.15", "0.30"]:
            for seed in ((1, 2, 3) if scn == "prior" else (1,)):
                rng = np.random.default_rng(1000 * n + seed)
                S = make_S(rng, scn, n, 3000)
                R = pq.occ_marginal(S, n, pri, None, {})
                good = R["quad"]["reason"] == 0
                lw = R["logw"][good]
                w = np.exp(lw - lw.max(axis=0))
                rows.append({"nocc": n, "S_from": scn, "seed": 1000 * n + seed, "draws": int(good.sum()),
                             "kish_percent": [fnum(100 * w[:, j].sum() ** 2 / np.sum(w[:, j] ** 2) / len(w))
                                              for j in range(6)],
                             "pareto_k_half_t_050": pareto_k_of_weights(w[:, 0]),
                             "weights_flagged": int((~R["quad"]["ok_weight"][good]).sum())})
    return {"alternatives": alternatives, "rows": rows}


def section_one_minus_r2_sensitivity():
    """Change of log m (fitted prior) when the supplied 1 - r^2 is multiplied by a factor."""
    pri = priors_of("default")[:1]
    out = []
    for cid in ["n2_near_singular_8", "n2_near_singular_12"]:
        c = [x for x in REF["cases"] if x["id"] == cid][0]
        def lm(f):
            # the consistency check of the fourth column is bypassed on purpose:
            # the first three columns are rebuilt to match the altered 1 - r^2
            omr2 = c["one_minus_r2"] * f
            S12 = math.copysign(math.sqrt((1 - omr2) * c["S11"] * c["S22"]), c["S12"])
            return pq.occ_marginal(np.array([[c["S11"], c["S22"], S12, omr2]]), 2, pri, None, {})["logm"][0, 0]
        base = lm(1.0)
        out.append({"case": cid, "one_minus_r2": c["one_minus_r2"],
                    "change_in_logm": {str(f): fnum(lm(f) - base) for f in (0.1, 0.99, 1.01, 10.0)}})
    return out


SECTIONS = [("reference_cases", section_reference_cases),
            ("inner_integral_vs_closed_form", section_inner_integral),
            ("broken_grid", section_broken_grid),
            ("importance_weighting", section_importance),
            ("fitted_redraw", section_fitted_redraw),
            ("quantile_map", section_quantile_map),
            ("calibration", section_calibration),
            ("weight_overlap", section_weight_overlap),
            ("one_minus_r2_sensitivity", section_one_minus_r2_sensitivity),
            ("rejected_grids", section_rejected_grids),
            ("near_singular_random_S", section_near_singular),
            ("random_S", section_random_S),
            ("redraw", section_redraw)]


def main():
    """With no argument every section is recomputed. With section names as
    arguments only those are recomputed and merged into the existing file."""
    import sys
    wanted = sys.argv[1:]
    path = os.path.join(HERE, "design_evidence.json")
    if wanted:
        doc = json.load(open(path))
    else:
        doc = {}
    doc["what"] = "Measurements with prototype_quadrature.py (Python port of the MATLAB algorithm). Not read by any test."
    doc["defaults"] = pq.DEFAULTS
    doc["fine_grid"] = FINE
    for name, fun in SECTIONS:
        if wanted and name not in wanted:
            continue
        t = time.time()
        with np.errstate(all="ignore"):
            doc[name] = fun()
        print("%-32s %.0f s" % (name, time.time() - t), flush=True)
    with open(path, "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    print("wrote design_evidence.json")


if __name__ == "__main__":
    main()
